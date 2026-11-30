"""A452 (registered in paper/docs/registered_experiments.md, "A452"): a calibrated null for the A447 tier-P difference in
differences. In the 43 patients with adjacent-normal epithelium, adjacent-normal fibroblasts, cancer cells and tumour
fibroblasts (`a447.Quad`, A447 caches), DiD = (C_adj epi - C_cancer) - (C_adj fib - C_tumour fib), C = signed coherence on
14 clock genes after the cohort x chemistry residualiser shared by the four units.

  power  calibration of the two registered nulls on simulated clocks (`a441.simulate_counts`: clock genes permuted within
         stratum, a uniform-phase clock thinned in at scale s per unit), choice of the null, power at P1 / P2, and the
         companion DiDs (non-clock genes). No clock-gene statistic of the real units is computed.  -> output/a452/power/
           calibration.csv power.csv decision.csv companions.csv
  score  H452.1 (DiD, calibrated p, companion q95), leave-one-cohort-out, cohort-stratified and per-cancer DiD, core loop with
         the three-gene drop null and the paired 14-minus-core difference.  `--check` scrambles the clock genes of every unit
         (code check, no real value), `--go` is the one registered run.         -> output/a452/score[_check]/
           h1.csv loco.csv strata.csv per_cancer.csv core.csv drops.csv

Nulls: N1 cohort-stratified patient bootstrap (a patient's four units together, residualiser rebuilt), p1 = (1 + #{DiD_b <= 0})
/ (1 + B); N2 the A447 within-patient swap null at the recalibrated level alpha*. N1 is used if its rejection rate is <= 0.06
in every null scenario. Seeds [452, ...].

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a452.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a441 as P  # noqa: E402
import a447 as Q  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402

OUT = Q.U.OUT / "a452"
BASE, CORE, log = Q.BASE, Q.CORE, Q.log
SEED = 452
TRIO = ("PER1", "PER2", "NR1D1")
B_CAL, B_SCORE, N_SWAP, N_CAL, N_POW, N_SET = 500, 2000, 1000, 2000, 500, 200
ALPHA, CAL_MAX = 0.05, 0.06
NULLS = {"Z0": (0.75, 0.75, 0.75, 0.75), "Z1": (0.0, 0.0, 0.0, 0.0), "Z2": (0.5, 0.75, 0.5, 0.75)}
ALTS = {"P1": (0.75, 0.75, 0.0, 0.75), "P2": (0.75, 0.75, 0.375, 0.75)}  # order: adj epi, adj fib, cancer, tumour fib
_S = {}


# ---- the four units ------------------------------------------------------------------------------------------------------------

def quad(check: bool = False) -> tuple[Q.Quad, pd.Series]:
    """The A447 tier-P Quad (as `a447.stage_score`) and the cancer of each of its patients; `check` scrambles the clock genes."""
    units, donors = Q.load_units(SimpleNamespace(smoke=False, jobs=1, genome_jobs=1))
    adj = Q.adjacent_frames(units, donors)
    can = pd.concat([f["cancer"] for f in units.values() if "cancer" in f])
    fib = pd.concat([f["fib"] for f in units.values() if "fib" in f])
    ep, fa = adj[Q.ADJ[0]], adj[Q.ADJ[1]]
    allfour = sorted(set(ep.donor) & set(fa.donor) & set(can.donor) & set(fib.donor))
    q = Q.Quad(*(f[f.donor.isin(allfour)] for f in (ep, fa, can, fib)))
    if check:
        q.units = [Q.Unit(Q.scramble(u.G, 50 + i)) for i, u in enumerate(q.units)]
    return q, donors.set_index("donor").cancer.reindex(q.donors)


def resid(strata: np.ndarray) -> np.ndarray:
    """Residual maker of an intercept plus one-hot strata (`a441.Unit`)."""
    Z = pd.get_dummies(pd.Series(strata), drop_first=True).to_numpy(float).reshape(len(strata), -1)
    M = np.column_stack([np.ones(len(strata)), Z])
    return np.eye(len(strata)) - M @ np.linalg.pinv(M)


def did(cnt, dep, R, wf) -> float:
    """DiD of four count arrays (units in the Quad order: adj epi, adj fib, cancer, tumour fib) on waveform wf."""
    C = [signed_coherence(R @ np.log((c + 0.5) / d[:, None]), wf) for c, d in zip(cnt, dep)]
    return (C[0] - C[2]) - (C[1] - C[3])


def boot_draws(cnt, dep, strata, cohort, B, rng, wfs) -> np.ndarray:
    """N1: B x len(wfs) DiDs on patient resamples within cohort (four units together, residualiser rebuilt); `cnt` holds the
    columns of BASE, each waveform reads its genes by position."""
    groups = [np.flatnonzero(cohort == k) for k in np.unique(cohort)]
    cols = [[BASE.genes.index(g) for g in w.genes] for w in wfs]
    out = np.empty((B, len(wfs)))
    for b in range(B):
        i = np.concatenate([rng.choice(g, len(g)) for g in groups])
        R = resid(strata[i])
        for j, (w, cj) in enumerate(zip(wfs, cols)):
            out[b, j] = did([c[i][:, cj] for c in cnt], [d[i] for d in dep], R, w)
    return out


def p_boot(draws) -> float:
    return float((1 + np.sum(np.asarray(draws) <= 0)) / (1 + len(draws)))


def swap_p(q: Q.Quad, cnt, dep, rng) -> tuple[float, float]:
    """N2: the A447 within-patient swap test (DiD, p)."""
    return q.test(cnt, dep, N_SWAP, rng)


# ---- power stage ---------------------------------------------------------------------------------------------------------------

def sim_task(t):
    scen, scales, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    q = _S["q"]
    cnt = [P.simulate_counts(u, "s", s, np.nan, np.random.default_rng([SEED, 1, int(scen[1:]) + (100 if scen[0] == "P" else 0), rep, i]))
           for i, (u, s) in enumerate(zip(q.units, scales))]
    dep = [u.depth for u in q.units]
    rng = np.random.default_rng([SEED, 2, int(scen[1:]) + (100 if scen[0] == "P" else 0), rep])
    d = did(cnt, dep, q.R, BASE)
    p1 = p_boot(boot_draws(cnt, dep, _S["strata"], q.cohort, B_CAL, rng, [BASE])[:, 0])
    _, p2 = swap_p(q, cnt, dep, rng)
    return dict(scenario=scen, rep=rep, did=d, p_boot=p1, p_swap=p2)


def init(state):
    _S.update(state)


def companion_dids(q: Q.Quad, kind: str, n: int, rng) -> np.ndarray:
    """DiD of n pseudo-waveform sets of one family, one gene set per draw shared by the four units (matched on their mean
    log level over the genes all four carry)."""
    lm = pd.concat([u.log_mean() for u in q.units], axis=1, join="inner").mean(1)
    ws = pseudo_waveforms(lm, n, rng, BASE, kind)
    dep = [u.depth for u in q.units]
    return np.array([did([u.counts(w.genes) for u in q.units], dep, q.R, w) for w in ws])


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    q, _ = quad()
    strata = q.units[2].stratum
    n_cal, n_pow = (20, 10) if args.smoke else (N_CAL, N_POW)
    log(f"tier P: {q.n} patients, {len(set(q.cohort))} cohorts")
    tasks = [(s, sc, r) for s, sc in NULLS.items() for r in range(n_cal)] + [(s, sc, r) for s, sc in ALTS.items() for r in range(n_pow)]
    with Pool(args.jobs, initializer=init, initargs=(dict(q=q, strata=strata),)) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=4)):
            rows.append(r)
            if (i + 1) % 500 == 0:
                log(f"{i + 1} / {len(tasks)} draws ({(time.time() - t0) / 60:.1f} min)")
    D = pd.DataFrame(rows).sort_values(["scenario", "rep"])
    D.to_csv(out / "draws.csv", index=False)
    nul = D[D.scenario.isin(NULLS)]
    cal = nul.groupby("scenario").agg(n=("rep", "size"), mean_did=("did", "mean"), sd_did=("did", "std"),
                                      reject_boot=("p_boot", lambda p: float(np.mean((p < ALPHA)))),
                                      reject_swap=("p_swap", lambda p: float(np.mean(p < ALPHA))),
                                      swap_q05=("p_swap", lambda p: float(np.quantile(p, ALPHA)))).reset_index()
    alpha_star = float(cal.swap_q05.min())
    use = "N1" if bool((cal.reject_boot <= CAL_MAX).all()) else "N2"
    cal.to_csv(out / "calibration.csv", index=False)
    alt = D[D.scenario.isin(ALTS)]
    pw = alt.groupby("scenario").apply(lambda g: pd.Series(dict(
        n=len(g), mean_did=g.did.mean(), power_N1=float(np.mean((g.p_boot < ALPHA) & (g.did > 0))),
        power_N2=float(np.mean((g.p_swap < alpha_star) & (g.did > 0)))))).reset_index()
    pw.to_csv(out / "power.csv", index=False)
    power_p1 = float(pw.set_index("scenario").loc["P1", f"power_{use}"])
    dec = pd.DataFrame([dict(null=use, alpha_star=alpha_star, power_P1=power_p1, scored=bool(power_p1 >= 0.8))])
    dec.to_csv(out / "decision.csv", index=False)
    crow = []
    for j, kind in enumerate(("matched", "responsive"), 1):
        v = companion_dids(q, kind, 20 if args.smoke else N_SET, np.random.default_rng([SEED, 41, j]))
        np.save(out / f"companions_{kind}.npy", v)
        crow.append(dict(family=kind, n_sets=len(v), median=np.median(v), q05=np.quantile(v, .05), q95=np.quantile(v, .95)))
    pd.DataFrame(crow).to_csv(out / "companions.csv", index=False)
    pd.set_option("display.width", 200)
    log("calibration\n" + cal.round(4).to_string(index=False) + "\npower\n" + pw.round(4).to_string(index=False)
        + "\ndecision\n" + dec.to_string(index=False) + "\ncompanions\n" + pd.DataFrame(crow).round(4).to_string(index=False)
        + f"\n({(time.time() - t0) / 60:.1f} min)")


# ---- score ---------------------------------------------------------------------------------------------------------------------

def test(q: Q.Quad, keep: np.ndarray, use: str, alpha_star: float, B: int, rng, wfs=(BASE,)):
    """DiD (each waveform), its calibrated p (first waveform) and the N1 draws, on the patients `keep` (residualiser rebuilt)."""
    strata = q.units[2].stratum[keep]
    R = resid(strata)
    cnt = [u.counts(BASE.genes)[keep] for u in q.units]
    dep = [u.depth[keep] for u in q.units]
    cols = [[BASE.genes.index(g) for g in w.genes] for w in wfs]
    obs = np.array([did([c[:, cj] for c in cnt], dep, R, w) for w, cj in zip(wfs, cols)])
    draws = boot_draws(cnt, dep, strata, q.cohort[keep], B, rng, list(wfs))
    if use == "N1":
        p = p_boot(draws[:, 0])
    else:
        sub = Q.Quad.__new__(Q.Quad)
        sub.n, sub.R = int(keep.sum()), R
        p = swap_p(sub, cnt, dep, rng)[1]
    return obs, p, draws


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    dec = pd.read_csv(OUT / "power" / "decision.csv").iloc[0]
    if not args.check and not bool(dec.scored):
        sys.exit("power at P1 below 0.8: not decidable (registered); not scored")
    use, a_star = dec["null"], float(dec.alpha_star)
    level = ALPHA if use == "N1" else a_star
    comp = {k: np.load(OUT / "power" / f"companions_{k}.npy") for k in ("matched", "responsive")}
    q, cancer = quad(check=args.check)
    B = 200 if args.check else B_SCORE
    allp = np.ones(q.n, bool)
    # H452.1 with the core loop on the same resamples
    obs, p, draws = test(q, allp, use, a_star, B, np.random.default_rng([SEED, 61]), (BASE, CORE))
    lo, hi = np.quantile(draws[:, 0], [.05, .95])
    pair = draws[:, 0] - draws[:, 1]
    h1 = dict(hypothesis="H452.1", null=use, level=level, n_patients=q.n, n_cohorts=len(set(q.cohort)), DiD=obs[0], p=p,
              boot_lo90=lo, boot_hi90=hi, matched_q95=float(np.quantile(comp["matched"], .95)),
              responsive_q95=float(np.quantile(comp["responsive"], .95)),
              matched_pct=float(np.mean(comp["matched"] < obs[0]) * 100), n_boot=B)
    h1["PASS"] = bool(obs[0] > 0 and p < level and obs[0] > h1["matched_q95"])
    pd.DataFrame([h1]).to_csv(out / "h1.csv", index=False)
    log(f"H452.1 done ({(time.time() - t0) / 60:.1f} min)")
    # leave one cohort out
    rows = []
    for i, k in enumerate(sorted(set(q.cohort))):
        keep = q.cohort != k
        o, pk, _ = test(q, keep, use, a_star, B, np.random.default_rng([SEED, 62, i]))
        rows.append(dict(cohort_out=k, n_patients=int(keep.sum()), DiD=o[0], p=pk, below_level=bool(pk < level)))
    pd.DataFrame(rows).to_csv(out / "loco.csv", index=False)
    # cohort-stratified: within-cohort DiDs (cohorts with >= 6 patients), patient-weighted, N1 interval
    big = [k for k in sorted(set(q.cohort)) if np.sum(q.cohort == k) >= 6]
    srows, sd = [], []
    for i, k in enumerate(big):
        keep = q.cohort == k
        o, _, dr = test(q, keep, "N1", a_star, B, np.random.default_rng([SEED, 63, i]))
        srows.append(dict(cohort=k, n_patients=int(keep.sum()), DiD=o[0]))
        sd.append(dr[:, 0] * keep.sum())
    S = pd.DataFrame(srows)
    if len(S):
        w = S.n_patients.sum()
        sdraw = np.sum(sd, 0) / w
        S = pd.concat([S, pd.DataFrame([dict(cohort="stratified", n_patients=int(w), DiD=float((S.DiD * S.n_patients).sum() / w),
                                             lo90=np.quantile(sdraw, .05), hi90=np.quantile(sdraw, .95), p_boot=p_boot(sdraw))])])
    S.to_csv(out / "strata.csv", index=False)
    # per cancer (descriptive)
    crows = []
    for i, c in enumerate(sorted(cancer.dropna().unique())):
        keep = (cancer == c).to_numpy()
        if keep.sum() < 6:
            continue
        o, pc, dr = test(q, keep, "N1", a_star, B, np.random.default_rng([SEED, 64, i]))
        crows.append(dict(cancer=c, n_patients=int(keep.sum()), DiD=o[0], lo90=np.quantile(dr[:, 0], .05),
                          hi90=np.quantile(dr[:, 0], .95), p_boot=pc))
    pd.DataFrame(crows).to_csv(out / "per_cancer.csv", index=False)
    # core loop: drop null over all 364 three-gene drops (A336 rule) and the paired difference
    from itertools import combinations
    cnt = [u.counts(BASE.genes) for u in q.units]
    dep = [u.depth for u in q.units]
    drows = []
    for g3 in combinations(BASE.genes, 3):
        w = BASE.drop(list(g3))
        cj = [BASE.genes.index(g) for g in w.genes]
        drows.append(dict(dropped="+".join(g3), trio=set(g3) == set(TRIO), DiD=did([c[:, cj] for c in cnt], dep, q.R, w)))
    Dd = pd.DataFrame(drows)
    Dd.to_csv(out / "drops.csv", index=False)
    trio = float(Dd[Dd.trio].DiD.iloc[0])
    plo, phi = np.quantile(pair, [.05, .95])
    pd.DataFrame([dict(DiD_14=obs[0], DiD_core=obs[1], trio_drop_DiD=trio, drop_pct=float(np.mean(Dd.DiD < trio) * 100),
                       n_drops=len(Dd), diff_14_minus_core=obs[0] - obs[1], pair_lo90=plo, pair_hi90=phi,
                       pair_excludes_0=bool(plo > 0 or phi < 0), trio_low_tail=bool(np.mean(Dd.DiD < trio) < 0.05))]
                 ).to_csv(out / "core.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("h1\n" + pd.read_csv(out / "h1.csv").round(4).T.to_string() + "\nloco\n" + pd.read_csv(out / "loco.csv").round(4).to_string(index=False)
        + "\nstrata\n" + pd.read_csv(out / "strata.csv").round(4).to_string(index=False)
        + "\nper cancer\n" + pd.read_csv(out / "per_cancer.csv").round(4).to_string(index=False)
        + "\ncore\n" + pd.read_csv(out / "core.csv").round(4).T.to_string() + f"\ndone {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true", help="power: 20 / 10 draws, 20 companion sets")
    ap.add_argument("--check", action="store_true", help="score code check on scrambled clock genes")
    ap.add_argument("--go", action="store_true", help="the one registered scoring run")
    args = ap.parse_args()
    if args.stage == "score" and not (args.check or args.go):
        sys.exit("score needs --check or --go")
    limit_threads(1)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
