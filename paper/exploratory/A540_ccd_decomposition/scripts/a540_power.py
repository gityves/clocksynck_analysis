"""A540 power note (simulation only): can the bulk CCD rise be decomposed into coupling, shape and variance share of the cancer cells K?
Registered in paper/docs/registered_experiments.md ("A540"). Builds on the A539 simulation (`A539_mixing/scripts/a539_power.py`: real baselines of the
240 patients / 13 cohorts, clock genes permuted gene-wise across patients within cohort and compartment, then a planted state; the real clock-gene counts
enter only `simulate`, the estimators take `Sim` objects only).

Per simulated cohort: S and K counts ~ Binomial(depth, f'); observed fractions h_K, h_S; B = w_p h_K + (1 - w_p) h_S (A539 M_obs).
Counterfactuals (same w_p and S):
  B_shuf   K of a random other patient of the cohort (derangement), 50 draws
  B_res    K's clock-gene deviation y - cohort mean (y = log((c + 0.5) / d)) is split by the clocksync projector L of the 14 genes (pooled-count weights of the
           cohort's simulated K counts) into plane = (dev L') X' and residual = dev - plane; the residual is permuted gene-wise across patients, dev' = plane +
           permuted residual, and mapped back to fractions h'_K = h_K exp(dev' - dev) (zero counts stay zero); 50 draws
  B_scale  dev scaled per gene by sqrt(var_S / var_K) (cohort-wise variances of the observed log fractions), h'_K = h_K exp((s - 1) dev)
Components: coupling = CCD(B_shuf) - CCD(B); shape = CCD(B) - CCD(B_res); share = CCD(B) - CCD(B_scale); total = CCD(B) - CCD(S). CCD per cohort, patient-weighted;
90 % bootstrap over patients within cohorts (shared multiplicities across profiles and draws; randomisation draws averaged inside each bootstrap replicate).
Scenarios (K state planted in the clock plane, S as in A539 with r_S calibrated to C_S 0.78):
  n    independent phases, K circle, per-gene clock-gene variance of K = that of S (r_K solved: pooled mean ratio of per-gene log-fraction variances = 1)
  c    K phase = S phase with probability 0.3, else independent (mean resultant length of the phase difference = 0.3, the coupling of A423)
  s    K static off-plane axis (one random unit gene vector orthogonal to the plane and the constant, patient loadings N(0, .)) carrying 30 % of K's planted
       clock-gene variance; the plane part is scaled by sqrt(0.7)
  v    K variance ratio 2 (r_K solved)
  all  c + s + v
`--stage calibrate` solves r_K for ratio 1 and 2. The A539 C targets (C_S 0.78, C_K 0.44) are not compatible with var_K = var_S; realised C reported.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A540_ccd_decomposition/scripts/a540_power.py --stage all --jobs 4
    python a540_power.py --check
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
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A539_mixing/scripts"))
import a539_power as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import projector  # noqa: E402

OUT = HERE.parents[1] / "output"
A539_OUT = A.OUT
BASE, G, GENES = A.BASE, A.G, A.GENES
SEED = 540
N_DRAW = 50
SCEN = {"n": dict(p=0.0, sf=0.0, ratio=1), "c": dict(p=0.3, sf=0.0, ratio=1), "s": dict(p=0.0, sf=0.3, ratio=1),
        "v": dict(p=0.0, sf=0.0, ratio=2), "all": dict(p=0.3, sf=0.3, ratio=2)}
PLANTS = {"coupling": ["c", "all"], "shape": ["s", "all"], "share": ["v", "all"]}
COMP = {"coupling": ("B_shuf", "B"), "shape": ("B", "B_res"), "share": ("B", "B_scale"), "total": ("B", "S")}
log = A.log
Xc = BASE.X - BASE.X.mean(0)


def axis_vector(rng):
    """Unit gene vector orthogonal to the clock plane columns and the constant."""
    M = np.column_stack([np.ones(G), BASE.X])
    v = rng.normal(size=G)
    v -= M @ np.linalg.lstsq(M, v, rcond=None)[0]
    return v / np.linalg.norm(v)


def simulate(cohorts, scn, rS, rK, rng, draws=N_DRAW, single=False):
    sc = SCEN[scn]
    tot = 0.5 * float((BASE.X ** 2).sum())  # clock-gene variance of a circular state of unit r: r^2 / 2 * ||X||^2
    y, var = {}, []
    for c in cohorts:
        n = c.n
        perm = lambda f: f[rng.permuted(np.tile(np.arange(n), (G, 1)), axis=1).T, np.arange(G)]  # noqa: E731
        fK = perm(np.maximum(c._cK, 0.5) / c.dK[:, None])
        fS = perm(np.maximum(c._cS, 0.5) / c.dS[:, None])
        thS = rng.uniform(0, 2 * np.pi, n)
        thK = np.where(rng.random(n) < sc["p"], thS, rng.uniform(0, 2 * np.pi, n))
        lS = A.state(thS, "circle", rS, rng) @ BASE.X.T
        lK = A.state(thK, "circle", rK * np.sqrt(1 - sc["sf"]), rng) @ BASE.X.T
        if sc["sf"] > 0:
            lK = lK + rng.normal(size=(n, 1)) * np.sqrt(sc["sf"] * rK ** 2 * tot) * axis_vector(rng)[None, :]
        cS = rng.binomial(c.dS.astype(np.int64)[:, None], np.minimum(fS * np.exp(lS), 1))
        cK = rng.binomial(c.dK.astype(np.int64)[:, None], np.minimum(fK * np.exp(lK), 1))
        yS, yK = np.log((cS + 0.5) / c.dS[:, None]), np.log((cK + 0.5) / c.dK[:, None])
        var.append((n, np.mean(yK.var(0)) / np.mean(yS.var(0))))
        if single:
            y[c.name] = {"S": c.R @ yS, "K": c.R @ yK}
            continue
        hK, hS = cK / c.dK[:, None], cS / c.dS[:, None]
        eps = (0.5 / c.dW)[:, None]
        lg = lambda hk: c.R @ np.log(c.w[:, None] * hk + (1 - c.w[:, None]) * hS + eps)  # noqa: E731
        dev = yK - yK.mean(0)
        L = projector(pd.DataFrame(cK, columns=GENES), BASE, counts=True)
        plane = (dev @ L.T) @ BASE.X.T
        res = dev - plane
        s = np.sqrt(yS.var(0) / yK.var(0))
        shuf, resd = [], []
        for _ in range(draws):
            pi = rng.permutation(n)
            pi = pi[(np.argsort(pi) + 1) % n]
            shuf.append(lg(hK[pi]))
            r2 = res[rng.permuted(np.tile(np.arange(n), (G, 1)), axis=1).T, np.arange(G)]
            resd.append(lg(hK * np.exp(plane + r2 - dev)))
        y[c.name] = {"S": c.R @ yS, "K": c.R @ yK, "B": lg(hK), "B_scale": lg(hK * np.exp((s - 1) * dev)),
                     "B_shuf": shuf, "B_res": resd}
    w = np.array([v[0] for v in var], float)
    return A.Sim(y, A._TOKEN), float(np.average([v[1] for v in var], weights=w))


def coherence(sim, cohorts, p):
    A._need(sim)
    return float(np.average([signed_coherence(sim.y[c.name][p], BASE) for c in cohorts], weights=[c.n for c in cohorts]))


# ---- calibration of r_K ------------------------------------------------------------------------------------------------
_C: dict = {}


def cal_task(t):
    ratio, r, k = t
    limit_threads(1)
    rng = np.random.default_rng([SEED, 1, int(r * 1000), k])
    sim, v = simulate(_C["cohorts"], "n", _C["rS"], r, rng, single=True)
    return ratio, r, v, coherence(sim, _C["cohorts"], "K")


def stage_calibrate(cohorts, jobs, reps):
    rS = float(pd.read_csv(A539_OUT / "power/calibration.csv").set_index("comp").r["S"])
    _C.update(cohorts=cohorts, rS=rS)
    grid = np.round(np.arange(0.2, 4.01, 0.2), 2)
    with Pool(jobs) as p:
        res = p.map(cal_task, [(0, r, k) for r in grid for k in range(reps)], chunksize=4)
    T = pd.DataFrame(res, columns=["x", "r", "var_ratio", "C_K"]).groupby("r")[["var_ratio", "C_K"]].mean().reset_index()
    T.to_csv(OUT / "power/calibration_grid.csv", index=False)
    cal = {1: float(np.interp(1, np.maximum.accumulate(T.var_ratio), T.r)), 2: float(np.interp(2, np.maximum.accumulate(T.var_ratio), T.r))}
    pd.DataFrame([dict(ratio=k, r_K=v, r_S=rS) for k, v in cal.items()]).to_csv(OUT / "power/calibration.csv", index=False)
    log(f"calibration r_S {rS:.3f}; r_K {cal}\n{T.round(3).to_string(index=False)}")
    return rS, cal


# ---- replicates --------------------------------------------------------------------------------------------------------
_S: dict = {}


def effects(sim, cohorts, rng, nb):
    A._need(sim)
    wts = np.array([c.n for c in cohorts], float)
    acc = {}
    for c in cohorts:
        m = np.vstack([np.ones((1, c.n)), rng.multinomial(c.n, np.full(c.n, 1 / c.n), size=nb)])
        for p in ("S", "B", "B_scale"):
            acc[p] = acc.get(p, 0) + c.n * A.ccd_boot(sim.y[c.name][p], m) / wts.sum()
        for p in ("B_shuf", "B_res"):
            acc[p] = acc.get(p, 0) + c.n * np.mean([A.ccd_boot(v, m) for v in sim.y[c.name][p]], axis=0) / wts.sum()
    out = {}
    for k, (a, b) in COMP.items():
        d = acc[a] - acc[b]
        out[k] = (d[0], np.quantile(d[1:], 0.05), np.quantile(d[1:], 0.95))
    return {p: v[0] for p, v in acc.items()}, out


def rep_task(t):
    scn, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([SEED, 3, list(SCEN).index(scn), rep])
    cohorts = _S["cohorts"]
    sim, ratio = simulate(cohorts, scn, _S["rS"], _S["rK"][SCEN[scn]["ratio"]], rng, _S["draws"])
    pt, eff = effects(sim, cohorts, rng, _S["nb"])
    row = dict(scenario=scn, rep=rep, var_ratio_KS=ratio, C_S=coherence(sim, cohorts, "S"), C_K=coherence(sim, cohorts, "K"))
    row.update({f"CCD_{p}": v for p, v in pt.items()})
    for k, (e, lo, hi) in eff.items():
        row[f"{k}_est"], row[f"{k}_lo"], row[f"{k}_hi"], row[f"{k}_pass"] = e, lo, hi, bool(lo > 0)
    return row


def stage_power(cohorts, rS, rK, a):
    _S.update(cohorts=cohorts, rS=rS, rK=rK, nb=a.nb, draws=a.draws)
    tasks = [(s, i) for i in range(a.reps) for s in SCEN]
    t0, rows = time.time(), []
    with Pool(a.jobs) as p:
        for j, r in enumerate(p.imap_unordered(rep_task, tasks, chunksize=1)):
            rows.append(r)
            if (j + 1) % 20 == 0:
                log(f"{j + 1} / {len(tasks)} replicates ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(rows).sort_values(["scenario", "rep"])
    R.to_csv(OUT / "power/replicates.csv", index=False)
    comps = list(COMP)
    for k in comps:
        R[f"{k}_w"] = R[f"{k}_hi"] - R[f"{k}_lo"]
    agg = {}
    for k in comps:
        agg.update({f"{k}_pass": (f"{k}_pass", "mean"), f"{k}_est_median": (f"{k}_est", "median"), f"{k}_width_median": (f"{k}_w", "median")})
    agg.update({f"CCD_{p}": (f"CCD_{p}", "mean") for p in ("S", "B", "B_shuf", "B_res", "B_scale")})
    agg.update(var_ratio_KS=("var_ratio_KS", "mean"), C_S=("C_S", "mean"), C_K=("C_K", "mean"), reps=("rep", "size"))
    Pw = R.groupby("scenario").agg(**agg).reindex(list(SCEN)).reset_index()
    Pw.to_csv(OUT / "power/power.csv", index=False)
    dec = []
    for e, pl in PLANTS.items():
        pin = Pw[Pw.scenario.isin(pl)].set_index("scenario")[f"{e}_pass"]
        pout = Pw[~Pw.scenario.isin(pl)].set_index("scenario")[f"{e}_pass"]
        dec.append(dict(component=e, planted_in=",".join(pl), min_pass_planted=pin.min(), null_in=",".join(pout.index), max_pass_null=pout.max(),
                        decidable=bool(pin.min() >= 0.8 and pout.max() <= 0.1)))
    D = pd.DataFrame(dec)
    D.to_csv(OUT / "power/decision.csv", index=False)
    pd.set_option("display.width", 250)
    log("power\n" + Pw.round(3).T.to_string() + "\ndecision\n" + D.round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["calibrate", "power", "all"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--nb", type=int, default=500)
    ap.add_argument("--draws", type=int, default=N_DRAW)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    (OUT / "power").mkdir(parents=True, exist_ok=True)
    if a.check:
        a.reps, a.nb, a.draws = 2, 40, 4
    t0 = time.time()
    cohorts, _ = A.load_cohorts(a.check)
    log(f"{len(cohorts)} cohorts, {sum(c.n for c in cohorts)} patients")
    if a.stage in ("calibrate", "all"):
        rS, rK = stage_calibrate(cohorts, a.jobs, 2 if a.check else 12)
    else:
        t = pd.read_csv(OUT / "power/calibration.csv")
        rS, rK = float(t.r_S[0]), dict(zip(t.ratio.astype(int), t.r_K))
    if a.stage in ("power", "all"):
        stage_power(cohorts, rS, rK, a)
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
