"""SOFTWARE CALIBRATION of a joint "reorganized" verdict for `compass` stage 4 (2026-12-04, user: the brain-death claim
is a difference in organisation between arms, testable even when the organs share one phase in the reference arm;
"simulate first"). Simulated cohorts only (known truth); no paper data.

Question: do the organs' offsets move relative to each other between two arms? The order correlation (compass's
current arrangement test) needs a spread of phases in the reference arm; a joint distance over organs does not.
Each cohort: around-the-clock sampling, three stromal anchors and eight organs within ~1 h of each other (like the
GTEx body tissues, reference spread < 1 h), 1,500 non-clock genes without a rhythm. Scenarios on the case arm:
    null         nothing differs
    scatter05    each organ (not the anchors) shifted by N(0, 0.5 h), drawn per cohort (true reorganization)
    scatter1     the same with N(0, 1 h)
    shift2       one organ 2 h later (true reorganization, concentrated)
    quiet06      every organ's clock amplitude x 0.6, no phase change (no reorganization; noisier offsets in one arm)
    quiet_uneq   quiet06 with 40 control and 80 case donors (unequal arms)
    broad        a donor-level non-clock programme on every gene of the organs (no clock change)
Statistics per cohort (z_k: organ k's wrapped offset difference over a standardiser; anchors included):
    P   Q = sum z_k^2, z over the SD of the label-permutation null; p from the permutation distribution of Q itself
    B   Q = sum z_k^2, z over the bootstrap SD (donors resampled within arms, so arm-specific noise is kept); p from
        chi-square with K degrees of freedom (organs treated as independent)
Each statistic is also compared with 20 expression-matched and 20 responsive gene sets (its Q above each family's 95th
percentile), and with the current per-organ route (any organ's offset Holm-significant).

    RUN_CAP_GB=30 paper/common/run.sh reorganization_rule.py --stage sim --reps 30 --jobs 12 [--permutation aligned]
        [--tau 0.35]
    python reorganization_rule.py --stage score [--permutation aligned] [--tau 0.35]
--tau: gene-level noise SD across donors (log scale, clock and non-clock genes alike); default 0.05 (`simulate`'s,
the first runs). Recheck under real gene noise (port plan F7, 2026-12-05): 0.35, the GTEx median (A463b stage A, tau2
0.126).
Outputs: ../output/reorganization_rule[_aligned]/{draws.csv.gz, rates.csv}
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(ROOT / "paper"), str(ROOT / "clocksync" / "tests")]
import clocksync as cs  # noqa: E402
from clocksync import stats as S  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402
from clocksync.pairwise import companions  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from test_compass import _genome  # noqa: E402

OUT = HERE.parent / "output" / "reorganization_rule"
WF = cs.gtex()
ANCHORS = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9, 0.05),
           "pericyte": Compartment(0.8, 0.08)}
ORGANS = {f"organ{i}": (amp, ph) for i, (amp, ph) in enumerate(zip(
    (1.0, 0.8, 0.7, 0.9, 0.6, 0.75, 0.85, 0.65), (-0.6, -0.4, -0.2, 0.0, 0.1, 0.3, 0.45, 0.6)))}  # phase in h
SCENARIOS = ("null", "scatter05", "scatter1", "shift2", "quiet06", "quiet_uneq", "broad")
N_SETS, SET_PERM, SET_BOOT, CLOCK_PERM, CLOCK_BOOT = 20, 30, 30, 200, 100


TAU = 0.05  # set by --tau


def genome(t, n=1500, seed=1):
    """`test_compass._genome` with the gene-level noise SD of the clock genes (TAU) instead of its fixed 0.2, so that the
    gene sets carry the same noise as the clock."""
    if TAU == 0.05:
        return _genome(t, n, seed)  # the first runs, unchanged
    from clocksync._core.controls import RESPONSIVE_GENES
    rng = np.random.default_rng(seed)
    genes = list(WF.genes)
    lf = np.log(t[genes].to_numpy(float).mean(0) / t.depth.mean())
    names = list(RESPONSIVE_GENES) + [f"G{i}" for i in range(n - len(RESPONSIVE_GENES))]
    mu = rng.uniform(lf.min() - 1, lf.max() + 1, len(names))
    eta = rng.normal(0, TAU, (len(t), len(names)))
    x = rng.poisson(t.depth.to_numpy()[:, None] * np.exp(mu + eta)).astype(float)
    return pd.concat([t.reset_index(drop=True), pd.DataFrame(x, columns=names)], axis=1)


def cohort(scenario: str, seed: int):
    rng = np.random.default_rng([seed, 3])
    n0, n1 = (40, 80) if scenario == "quiet_uneq" else (60, 60)
    sd = {"scatter05": 0.5, "scatter1": 1.0}.get(scenario, 0.0)
    shift = rng.normal(0, sd, len(ORGANS)) if sd else np.zeros(len(ORGANS))
    if scenario == "shift2":
        shift[3] = 2.0
    amp = 0.6 if scenario in ("quiet06", "quiet_uneq") else 1.0
    arms = []
    for arm, n, s, a in (("control", n0, np.zeros(len(ORGANS)), 1.0), ("case", n1, shift, amp)):
        comps = dict(ANCHORS)
        for (k, (m, ph)), dh in zip(ORGANS.items(), s):
            comps[k] = Compartment(a * m * np.exp(-1j * (ph + dh) / HOURS), 0.1, mesor_sd=0)
        t, _ = simulate(WF, comps, n=n, window_h=(0, 24), seed=seed * 2 + (arm == "case"), depth=2e6, tau=TAU)
        t["resection"] = arm[:2] + t.resection
        arms.append(t.assign(arm=arm))
    t = pd.concat(arms, ignore_index=True)
    donors = t.groupby("resection").arm.first().rename("status").to_frame()
    t = genome(t.drop(columns="arm"), seed=seed + 10_000).rename(columns={"resection": "donor"})
    if scenario == "broad":
        genes = [c for c in t.columns if c not in ("donor", "compartment", "depth") and
                 pd.api.types.is_numeric_dtype(t[c])]
        rows = np.flatnonzero(t.compartment.isin(list(ORGANS)).to_numpy() &
                              (donors.status.reindex(t.donor) == "case").to_numpy())
        u = rng.normal(0, 0.35, t.donor.iloc[rows].nunique())
        u = pd.Series(u, index=t.donor.iloc[rows].unique()).reindex(t.donor.iloc[rows]).to_numpy()
        X = t[genes].to_numpy(float)
        X[rows] = rng.poisson(X[rows] * np.exp(u[:, None] * rng.normal(0, 1, len(genes))[None, :]))
        t[genes] = X
    return t, donors


PERMUTATION = "plain"  # set by --permutation; "aligned" keeps each donor's true-arm intercept (compass F1, 2026-12-05)


def read(t, donors, wf, n_perm, n_boot, seed):
    """Per compartment: wrapped offset difference, permutation SD, bootstrap SD, p; and the permutation p of Q_P."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            c = Dataset(t, anchors=list(ANCHORS), donors=donors, waveform=wf).contrast(
                "status", levels=("control", "case"), n_perm=n_perm, n_boot=n_boot, seed=seed, host_prior="arm",
                permutation=PERMUTATION)
        except (ValueError, np.linalg.LinAlgError, KeyError):
            return pd.DataFrame(), np.nan
    est = pd.Series(S.wrap(c.table.offset_diff_h.to_numpy(float)), index=c.table.index)
    nd = S.wrap(c.null["offset_diff_h"].to_numpy(float))
    psd = pd.Series(np.nanstd(nd, axis=0, ddof=1), index=c.null["offset_diff_h"].columns)
    ok = psd.index[np.isfinite(est[psd.index].to_numpy()) & (psd > 0).to_numpy()]
    q = float(((est[ok] / psd[ok]) ** 2).sum())
    qn = np.nansum((pd.DataFrame(nd, columns=psd.index)[ok] / psd[ok]) ** 2, axis=1)
    p_q = (1 + np.sum(qn >= q)) / (1 + len(qn))
    zq = (q - qn.mean()) / qn.std(ddof=1) if qn.std(ddof=1) > 0 else np.nan  # compass's standardised joint distance
    return pd.DataFrame(dict(est=est, psd=psd.reindex(est.index), bse=c.table.se_offset_diff_h.astype(float),
                             p=c.table.p_offset.astype(float), z_q=zq)), p_q


def replicate(scenario: str, seed: int) -> pd.DataFrame:
    t0 = time.time()
    t, donors = cohort(scenario, seed)
    tab, p_q = read(t, donors, WF, CLOCK_PERM, CLOCK_BOOT, seed)
    parts = [tab.assign(source="clock", p_qp=p_q)]
    for j, kind in enumerate(("matched", "responsive")):
        for i, w in enumerate(companions(t, N_SETS, kind, np.random.default_rng([seed, 31, j]), WF)):
            tb, pq = read(t, donors, w, SET_PERM, SET_BOOT, seed)
            parts.append(tb.assign(source=f"{kind}_{i}", p_qp=pq))
    print(f"{scenario} seed {seed}: {time.time() - t0:.0f} s", flush=True)
    return pd.concat(parts).rename_axis("compartment").reset_index().assign(scenario=scenario, seed=seed)


def _replicate(scenario, seed, permutation, tau=0.05):
    global PERMUTATION, TAU
    PERMUTATION, TAU = permutation, tau  # workers re-import the module
    return replicate(scenario, seed)


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.maximum.accumulate(np.minimum(1, p[o] * (len(p) - np.arange(len(p)))))
    out = np.empty_like(adj)
    out[o] = adj
    return out


def score(d: pd.DataFrame) -> pd.DataFrame:
    from scipy.stats import chi2
    rows = []
    for (scn, seed), g in d.groupby(["scenario", "seed"]):
        def stats(s):
            zp = (s.est / s.psd).where(np.isfinite(s.est / s.psd), 0.0)
            zb = (s.est / s.bse).where(np.isfinite(s.est / s.bse), 0.0)
            return float((zp ** 2).sum()), float((zb ** 2).sum()), int(np.isfinite(s.est / s.bse).sum())
        clk = g[g.source == "clock"]
        if clk.empty:
            continue
        qp, qb, k = stats(clk)
        r = dict(scenario=scn, seed=seed, P=clk.p_qp.iloc[0] < 0.05, B=chi2.sf(qb, k) < 0.05,
                 organ=bool((holm(clk.p.fillna(1).to_numpy()) < 0.05).any()))
        r["P_sets"], r["B_sets"] = r["P"], r["B"]
        r["P_sets_z"] = r["P"] if "z_q" in clk else np.nan
        for kind in ("matched", "responsive"):
            q = np.array([stats(s)[:2] for _, s in g[g.source.str.startswith(kind)].groupby("source")])
            r["P_sets"] &= qp > np.quantile(q[:, 0], 0.95)
            r["B_sets"] &= qb > np.quantile(q[:, 1], 0.95)
            if "z_q" in clk:
                zs = g[g.source.str.startswith(kind)].groupby("source").z_q.first().fillna(0.0).to_numpy()
                r["P_sets_z"] = bool(r["P_sets_z"]) and clk.z_q.iloc[0] > np.quantile(zs, 0.95)
        rows.append(r)
    s = pd.DataFrame(rows)
    cols = ["organ", "P", "P_sets", "B", "B_sets"] + (["P_sets_z"] if s.P_sets_z.notna().all() else [])
    s[cols] = s[cols].astype(float)
    out = s.groupby("scenario")[cols].mean().round(3)
    return out.assign(n=s.groupby("scenario").size()).reindex([x for x in SCENARIOS if x in out.index])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["sim", "score"], required=True)
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--permutation", choices=["plain", "aligned"], default="plain")
    ap.add_argument("--tau", type=float, default=0.05)
    a = ap.parse_args()
    global OUT, PERMUTATION, TAU
    PERMUTATION, TAU = a.permutation, a.tau
    if a.permutation == "aligned":
        OUT = OUT.with_name(OUT.name + "_aligned")
    if a.tau != 0.05:
        OUT = OUT.with_name(OUT.name + f"_tau{a.tau:g}")
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "sim":
        from joblib import Parallel, delayed
        from clocksync.config import limit_threads
        limit_threads(1)
        jobs = [(s, r) for r in range(a.reps) for s in SCENARIOS]
        parts = Parallel(n_jobs=a.jobs, verbose=5)(delayed(_replicate)(s, r, PERMUTATION, TAU) for s, r in jobs)
        pd.concat(parts, ignore_index=True).to_csv(OUT / "draws.csv.gz", index=False)
    d = pd.read_csv(OUT / "draws.csv.gz", keep_default_na=False, na_values=[""])
    r = score(d)
    r.to_csv(OUT / "rates.csv")
    print(r.to_string())


if __name__ == "__main__":
    main()
