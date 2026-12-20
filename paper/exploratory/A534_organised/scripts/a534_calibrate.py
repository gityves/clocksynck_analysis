"""A534 stage 1: calibration of the organised-variance ladder (R1 size, R2 second dimension) on timed GTEx tissues.

Registered in paper/docs/registered_experiments.md ("A534", "A534 stage-1 settings"). Per tissue x design (n = 65, 179) x
condition: (a) 200 random subsamples of all (fast-death) donors, (b) of deaths at 08-18 h, (c) gene-permuted copies of the
(a) subsamples (false positives), (d) gene-permuted copies with a planted static one-axis state (axis -42 deg, score ~ N(0,1):
plane variance of a uniform-phase cycle at the waveform amplitude). Permutation readouts (1,000 draws) on all 200 subsamples;
companions (100 matched + 100 responsive sets, 200 draws) on the first 100 subsamples of (a) and (b); (c) and (d) are
referenced to the companions of the same (a) subsample (same samples, only the clock genes changed). Donor pools: fast deaths
(Hardy 1-2) if >= 1.2 n, else all Hardy classes with Hardy as stratum, else not computed. Aggregates only: no per-donor row is
written.

    python a534_calibrate.py [--jobs 4] [--check]
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
sys.path.insert(0, str(HERE.parent))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.organised import organised_variance  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import gtex  # noqa: E402
from common.development import log_mean  # noqa: E402
from a534_inventory import HOSP, SIZES, TISSUES  # noqa: E402

OUT = HERE.parents[1] / "output" / "calibration"
WF = cs.gtex()
GENES = list(WF.genes)
AXIS = np.deg2rad(-42.0)
N_SUB, N_COMP, N_SETS, N_PERM, N_PERM_C = 200, 100, 100, 1000, 200
SEED = 534
COND = ("a", "b", "c", "d")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def pool_of(don, n, hosp):
    """Indices of the donor pool and the Hardy mode: fast deaths if >= 1.2 n, else all Hardy classes with Hardy stratum."""
    sel = (don.tod >= HOSP[0]) & (don.tod < HOSP[1]) if hosp else pd.Series(True, index=don.index)
    fast = np.flatnonzero((sel & don.hardy.isin(gtex.FAST)).to_numpy())
    if len(fast) >= 1.2 * n:
        return fast, "fast"
    allh = np.flatnonzero(sel.to_numpy())
    return (allh, "all_hardy_stratum") if len(allh) >= 1.2 * n else (None, "not_computed")


def design(counts, depth, hardy, idx, mode):
    c = counts.iloc[idx].reset_index(drop=True)
    d = np.asarray(depth)[idx]
    if mode == "fast":
        return c, d, None, None
    h = hardy[idx]
    lev = np.unique(h)
    return c, d, np.eye(len(lev))[np.searchsorted(lev, h)], h


def permuted_copy(c, d, strata, rng):
    """Each clock gene's fractions permuted across samples (within stratum), integer counts at the sample's own depths."""
    x = c[GENES].to_numpy(float)
    n, G = x.shape
    frac = x / d[:, None]
    groups = [np.arange(n)] if strata is None else [np.flatnonzero(strata == s) for s in np.unique(strata)]
    out = np.empty_like(frac)
    for m in groups:
        for j in range(G):
            out[m, j] = frac[rng.permutation(m), j]
    return np.round(out * d[:, None])


def read(c, d, Z, strata, n_perm, rng, wf=WF):
    r = organised_variance(c, d, wf, Z, strata=strata, n_perm=n_perm, rng=rng)
    return r.R1, r.R2, r.p1, r.p2


def companions(c, d, Z, strata, rng, n_sets=N_SETS):
    """R1 / R2 of 100 matched + 100 responsive pseudo-waveform sets on the same samples (200 draws each)."""
    lm = log_mean(c, d)
    out = {}
    for kind in ("matched", "responsive"):
        v = [read(c, d, Z, strata, N_PERM_C, rng, w)[:2] for w in pseudo_waveforms(lm, n_sets, rng, WF, kind)]
        out[kind] = np.array(v)
    return out


def plant(x, rng):
    a = rng.normal(0, 1, len(x))
    d = a[:, None] * np.array([np.cos(AXIS), np.sin(AXIS)])
    return thin_clock(x, WF.X, d, rng)


def task(args):
    key, n, quick = args
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t0 = time.time()
    ti = list(TISSUES).index(key)
    pb, don = gtex.load([TISSUES[key]], hardy=(0, 1, 2, 3, 4), genes="all")
    counts = pb.set_index("donor").drop(columns=["compartment", "depth"])
    if counts.columns.duplicated().any():
        counts = counts.T.groupby(level=0).sum().T
    depth = pb.depth.to_numpy(float)
    dn = don.loc[counts.index]
    hardy = dn.hardy.to_numpy()
    nsub, ncomp = (5, 5) if quick else (N_SUB, N_COMP)
    nsets = 10 if quick else N_SETS
    rows, modes = [], {}
    store = {c: [] for c in COND}  # per subsample: (R1, R2, p1, p2, passes1, passes2, q95 R1 matched, ..., ...)
    sub_a = None
    for cond in ("a", "b"):
        idx_pool, mode = pool_of(dn, n, cond == "b")
        modes[cond] = mode
        if idx_pool is None:
            continue
        subs = [np.random.default_rng([SEED, ti, n, 1 + (cond == "b"), k]).choice(idx_pool, n, replace=False) for k in range(nsub)]
        if cond == "a":
            sub_a, mode_a = subs, mode
        comp_a = []
        for k, idx in enumerate(subs):
            rng = np.random.default_rng([SEED, ti, n, 10 + (cond == "b"), k])
            c, d, Z, st = design(counts, depth, hardy, idx, mode)
            r = read(c, d, Z, st, N_PERM if not quick else 100, rng)
            comp = companions(c, d, Z, st, rng, nsets) if k < ncomp else None
            store[cond].append((r, comp))
            if cond == "a":
                comp_a.append(comp)
            if k % 20 == 0:
                log(key, n, cond, k, f"{time.time() - t0:.0f}s")
    # (c) and (d) on the (a) subsamples
    if sub_a is not None:
        for k, idx in enumerate(sub_a):
            rng = np.random.default_rng([SEED, ti, n, 20, k])
            c, d, Z, st = design(counts, depth, hardy, idx, modes["a"])
            xp = permuted_copy(c, d, st if st is None else st, rng)
            for cond in ("c", "d"):
                x = xp if cond == "c" else plant(xp, rng)
                cc = c.copy()
                cc[GENES] = x
                store[cond].append((read(cc, d, Z, st, N_PERM if not quick else 100, rng), store["a"][k][1]))
            if k % 50 == 0:
                log(key, n, "c/d", k, f"{time.time() - t0:.0f}s")
    for cond in COND:
        mode = modes["a" if cond in "acd" else "b"]
        S = store[cond]
        if not S:
            rows.append(dict(tissue=key, n=n, condition=cond, hardy_mode=mode, n_subsamples=0))
            continue
        R = np.array([s[0] for s in S])
        wc = [(s[0], s[1]) for s in S if s[1] is not None]
        row = dict(tissue=key, n=n, condition=cond, hardy_mode=mode, n_subsamples=len(S),
                   R1_med=np.median(R[:, 0]), R1_q05=np.quantile(R[:, 0], .05), R1_q95=np.quantile(R[:, 0], .95),
                   R2_med=np.median(R[:, 1]), R2_q05=np.quantile(R[:, 1], .05), R2_q95=np.quantile(R[:, 1], .95),
                   share_p1=np.mean(R[:, 2] < .05), share_p2=np.mean(R[:, 3] < .05), n_companion_subsamples=len(wc))
        if wc:
            q = {(j, kind): np.array([np.quantile(cmp[kind][:, j], .95) for _, cmp in wc]) for j in (0, 1)
                 for kind in ("matched", "responsive")}
            for j, nm in ((0, "R1"), (1, "R2")):
                r_ = np.array([r[j] for r, _ in wc])
                p_ = np.array([r[2 + j] for r, _ in wc])
                ok = (p_ < .05) & (r_ > q[(j, "matched")]) & (r_ > q[(j, "responsive")])
                row[f"pass_rung{j + 1}"] = ok.mean()
                row[f"{nm}_comp_q95_matched_med"] = np.median(q[(j, "matched")])
                row[f"{nm}_comp_q95_responsive_med"] = np.median(q[(j, "responsive")])
        rows.append(row)
    log(key, n, "done", f"{time.time() - t0:.0f}s")
    return rows


def usability(rates):
    out = []
    for n, g in rates.groupby("n"):
        ok = lambda cond: g[(g.condition == cond) & (g.n_subsamples > 0)].set_index("tissue")
        a, b, c, d = ok("a"), ok("b"), ok("c"), ok("d")
        comp_b = len(b)
        need = max(5, int(np.ceil(0.7 * comp_b))) if comp_b < 10 else 7
        calibrated = comp_b >= 5
        r1_b = int((b.pass_rung1 >= 0.8).sum()) if comp_b else 0
        r1_c = float(c.pass_rung1.max()) if len(c) else np.nan
        r2_a = int((a.pass_rung2 >= 0.8).sum()) if len(a) else 0
        r2_d = float(d.pass_rung2.max()) if len(d) else np.nan
        r2_b = int((b.pass_rung2 >= 0.8).sum()) if comp_b else 0
        out.append(dict(
            n=n, tissues_computed_b=comp_b, tissues_computed_a=len(a), b_calibrated=calibrated, need_b=need,
            r1_tissues_pass_ge_0p8_in_b=r1_b, r1_c_max_pass=r1_c, r1_c_median_pass=float(c.pass_rung1.median()) if len(c) else np.nan,
            r1_tissues_c_le_0p05=int((c.pass_rung1 <= .05).sum()) if len(c) else 0, tissues_c=len(c),
            rung1_usable=bool(calibrated and r1_b >= need and len(c) and (c.pass_rung1 <= .05).all()),
            r2_tissues_pass_ge_0p8_in_a=r2_a, r2_tissues_a=len(a), r2_d_max_pass=r2_d,
            r2_tissues_d_le_0p1=int((d.pass_rung2 <= .1).sum()) if len(d) else 0,
            r2_a_median_pass=float(a.pass_rung2.median()) if len(a) else np.nan,
            r2_d_median_pass=float(d.pass_rung2.median()) if len(d) else np.nan,
            rung2_usable=bool(len(a) and (a.pass_rung2 >= .8).all() and len(d) and (d.pass_rung2 <= .1).all()),
            r2_tissues_pass_ge_0p8_in_b=r2_b, r2_b_median_pass=float(b.pass_rung2.median()) if comp_b else np.nan,
            rung2_applicable_hospital_hours=bool(comp_b and b.pass_rung2.median() >= .8)))
    return pd.DataFrame(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--tissues", nargs="*", default=None)
    args = ap.parse_args()
    tasks = [(k, n, args.check) for n in SIZES for k in (args.tissues or TISSUES)]
    tasks.sort(key=lambda t: -t[1])
    t0 = time.time()
    with Pool(args.jobs) as p:
        res = [r for rows in p.imap_unordered(task, tasks) for r in rows]
    R = pd.DataFrame(res).sort_values(["n", "tissue", "condition"])
    out = OUT / ("check" if args.check else "")
    out.mkdir(exist_ok=True)
    R.to_csv(out / "rates.csv", index=False)
    U = usability(R) if not args.check else pd.DataFrame()
    U.to_csv(out / "usability.csv", index=False)
    log("finished", f"{time.time() - t0:.0f}s")
