"""A576: how wrong is a phase difference between two groups, measured on GTEx organs with a known hour of death?

    python a576.py run [--splits 6 --jobs 12]    reads.csv (aggregates: one row per split and organ or organ pair)
    python a576.py report                        slope, extra error, coverage on the organs not used to set them
Sudden deaths (Hardy 1-2) split at random into "control" and "case". same: nothing changed, true shift 0. swap: in the cases organ k is
replaced by their own organ j, true shift = timed offset of j minus k; k and j are kept out of the host. Clocksync's sign.
The timed offsets come from other persons than the reads: a random half (all hours), or the deaths outside 08-18 h.
Controlled access: hours of death stay in memory.
"""
import argparse
import sys
import warnings
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex as G  # noqa: E402

warnings.filterwarnings("ignore")
OUT = HERE.parents[1] / "output"
GENES = list(cs.gtex().genes)
AMP, PSI = np.asarray(cs.gtex().amp, float), np.asarray(cs.gtex().psi, float)
HRS = 12 / np.pi
WINDOWS = {"all hours": (0, 24), "08-18 h": (8, 18)}
MIN_DONORS = {"all hours": 100, "08-18 h": 60}
NOT_SOLID = ("Whole Blood", "Testis")
Z95 = 1.959964


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def timed_offsets(pb, tod, n_boot=200, seed=0):
    """Per organ: offset [h] of the 14 genes' cosinors on the recorded hour against the reference peak times, and its SE."""
    rng, out = np.random.default_rng(seed), {}
    for k, x in pb.groupby("compartment"):
        y = np.log((x[GENES].to_numpy(float) + .5) / x.depth.to_numpy(float)[:, None])
        y = y - y.mean(1, keepdims=True)
        t = tod.reindex(x.donor).to_numpy(float) / HRS
        X = np.column_stack([np.ones(len(t)), np.cos(t), np.sin(t)])
        ref = AMP * np.exp(1j * PSI)
        ref = ref - ref.mean()

        def offset(i):
            b = np.linalg.lstsq(X[i], y[i], rcond=None)[0]
            return np.sum((b[1] + 1j * b[2]) * np.conj(ref))
        z = offset(np.arange(len(t)))
        b = np.array([offset(rng.integers(0, len(t), len(t))) for _ in range(n_boot)])
        out[k] = dict(timed=-np.angle(z) * HRS, timed_se=np.std(wrap(-(np.angle(b * np.conj(z))) * HRS)), n=len(t))
    return pd.DataFrame(out).T


def read(pb, labels, anchors, targets):
    ds = cs.Dataset(pb, anchors=anchors)
    t = ds.contrast(labels, levels=("control", "case"), targets=targets, n_perm=0, n_boot=200).table
    return t


def one(pb, organs, split, pair):
    """pair None: nothing changed, every organ read; (k, j): organ k of the cases replaced by their organ j."""
    donors = np.sort(pb.donor.unique())
    lab = pd.Series(np.where(np.random.default_rng([576, split]).permutation(len(donors)) % 2, "case", "control"), index=donors)
    if pair is None:
        t, k = read(pb, lab, organs, organs), None
    else:
        k, j = pair
        case = pb.donor.map(lab) == "case"
        x = pd.concat([pb[~pb.compartment.isin(pair)], pb[(pb.compartment == k) & ~case], pb[(pb.compartment == j) & case].assign(compartment=k)])
        t = read(x, lab, [o for o in organs if o not in pair], [k])
    return [dict(split=split, organ=q, other=pair[1] if pair else q, d=r.offset_diff_h, se=r.se_offset_diff_h, n0=r.donors_control, n1=r.donors_case,
                 c0=r.c_control, c1=r.c_case) for q, r in t.iterrows()]


def run(splits, jobs, out, limit=None):
    pb, donors = G.load()
    pb = pb[~pb.compartment.isin(NOT_SOLID)]
    everyone, R, T = np.sort(donors.index.intersection(pb.donor.unique())), [], []
    for w, (a, b) in WINDOWS.items():
        inside = donors.index[(donors.tod >= a) & (donors.tod < b)]
        n = pb[pb.donor.isin(inside)].groupby("compartment").donor.nunique()
        organs = sorted(n.index[n >= MIN_DONORS[w]])
        x, tasks = pb[pb.compartment.isin(organs)].reset_index(drop=True), []
        for s in range(splits):
            if w == "all hours":
                reads = everyone[np.random.default_rng([576, 1, s]).permutation(len(everyone)) % 2 == 0]
            else:
                reads = np.intersect1d(everyone, inside)
            part = x[x.donor.isin(reads)].reset_index(drop=True)
            T.append(timed_offsets(x[~x.donor.isin(reads)], donors.tod, seed=s).rename_axis("organ").reset_index().assign(window=w, split=s))
            tasks += [(part, organs, s, p) for p in [None, *permutations(organs, 2)]]
        tasks = tasks[:limit] if limit else tasks
        print(w, len(reads), "persons read,", len(organs), "organs,", len(tasks), "fits", flush=True)
        r = Parallel(jobs, verbose=1)(delayed(_safe)(*t) for t in tasks)
        R.append(pd.DataFrame([q for v in r for q in v]).assign(window=w))
        pd.concat(R).to_csv(out / "reads.csv", index=False)
        pd.concat(T).to_csv(out / "timed.csv", index=False)


def _safe(*a):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    return one(*a)


def table(out):
    r = pd.read_csv(out / "reads.csv")
    t = pd.read_csv(out / "timed.csv").set_index(["window", "split", "organ"])
    k, j = (pd.MultiIndex.from_frame(r[["window", "split", c]]) for c in ("organ", "other"))
    r["true"] = wrap(t.timed.reindex(j).to_numpy() - t.timed.reindex(k).to_numpy())
    r["kind"] = np.where(r.organ == r.other, "same", "swap")
    r["se_true"] = np.where(r.kind == "swap", np.hypot(t.timed_se.reindex(j).to_numpy(), t.timed_se.reindex(k).to_numpy()), 0)
    organs = sorted(r.organ.unique())
    a = set(np.random.default_rng(576).permutation(organs)[:(len(organs) + 1) // 2])
    r["half"] = np.where(r.organ.isin(a) & r.other.isin(a), "set", np.where(~r.organ.isin(a) & ~r.other.isin(a), "check", "between"))
    r["error"] = wrap(r.d - r.true)
    return r[np.isfinite(r.d) & np.isfinite(r.se)]


def slope(q):
    """Read shift per hour of true shift, noise of the timed values removed."""
    return np.sum(q.d * q.true) / (np.sum(q.true ** 2) - np.sum(q.se_true ** 2))


def extra(q):
    """SD [h] of the error beyond the noise of the read and of the timed value."""
    return np.sqrt(max(np.mean(q.error ** 2 - q.se ** 2 - q.se_true ** 2), 0))


def organ_bootstrap(q, f, n=500):
    organs, rng, out = np.unique(q[["organ", "other"]]), np.random.default_rng(0), []
    for _ in range(n):
        m = pd.Series(rng.multinomial(len(organs), np.ones(len(organs)) / len(organs)), index=organs)
        w = m.reindex(q.organ).to_numpy() * m.reindex(q.other).to_numpy()
        out.append(f(q.loc[q.index.repeat(w)]))
    return np.nanquantile(out, [.05, .95])


def report(out):
    r, S = table(out).reset_index(drop=True), []
    for w, x in r.groupby("window", sort=False):
        same, swap = x[x.kind == "same"], x[x.kind == "swap"]
        a, b = swap[swap.half == "set"], swap[swap.half == "check"]
        tau = extra(a)
        wide = np.hypot(b.se, tau)
        cover = lambda q, se: (q.error.abs() <= Z95 * np.hypot(se, q.se_true)).mean()  # noqa: E731
        row = dict(window=w, donors_per_arm=same[["n0", "n1"]].median().mean(), se=same.se.median(), same_reads=len(same), same_cover=cover(same, same.se),
                   organs=x.organ.nunique(), tau_set=tau, tau_check=extra(b), tau_all=extra(swap), slope_all=slope(swap), slope_set=slope(a), slope_check=slope(b),
                   check_cover_noise=cover(b, b.se), check_cover_wide=cover(b, wide), check_limit_holds=(b.true.abs() - Z95 * b.se_true <= b.d.abs() + Z95 * wide).mean())
        for name, f in (("tau", extra), ("slope", slope)):
            row[f"{name}_all_lo"], row[f"{name}_all_hi"] = organ_bootstrap(swap, f)
        for name, lo, hi in (("0-0.5", 0, .5), ("0.5-1", .5, 1), ("1-1.5", 1, 1.5), ("1.5-2.5", 1.5, 2.5), ("2.5+", 2.5, 12)):
            q = b[(b.true.abs() >= lo) & (b.true.abs() < hi)]
            row |= {f"n {name} h": len(q), f"called, noise {name} h": (q.d.abs() > Z95 * q.se).mean(), f"called, wide {name} h": (q.d.abs() > Z95 * np.hypot(q.se, tau)).mean()}
        S.append(row)
    S = pd.DataFrame(S)
    S.to_csv(out / "summary.csv", index=False)
    print(S.round(3).T.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["run", "report"])
    ap.add_argument("--splits", type=int, default=6)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    run(a.splits, a.jobs, a.out, a.limit) if a.stage == "run" else report(a.out)
