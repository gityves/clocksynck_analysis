"""A539 power note (simulation only): can the mixing test separate composition, phase misalignment and a cancer-cell property?
Registered in paper/docs/registered_experiments.md ("A539", Power).

BLIND: no CCD or coherence of any real clock-gene profile is computed. The real clock-gene counts of K (cancer cells) and S (stromal-vascular) enter only
`simulate`, which permutes every gene independently across patients within cohort and compartment (real marginal means and spreads kept, covariance
broken) BEFORE a clock state is planted; the estimators (`ccd_boot`, `coherence`) accept `Sim` objects only. The companions are real non-clock genes.

Simulation per cohort (patients with K, S, W of `inventory.py`, real depths d_K, d_S, d_W and purities w_p):
  baseline fractions f_K, f_S (14 clock genes) = real fractions, permuted; planted state f' = f exp(X z) (X = clock waveform, z in the clock plane);
  K, S counts ~ Binomial(d, f'); observed fractions f^ = counts / d (the profiles the real analysis mixes);
  M_obs = w_p f^_K + (1 - w_p) f^_S;  M_fix: w = cohort median;  M_shuf: K of a random other patient of the cohort, w fixed;  M_obs_shuf: w_p, K shuffled;
  Wsim = Binomial(d_W, w_p f'_K + (1 - w_p) f'_S) (a sampled bulk; the analogue of the real W).
Scenarios: a composition only (K, S carry the same-shape circular state, independent phases; K weaker than S as in A486); b K unstructured; c K distorted
(state on one plane axis, same variance as a); d composition null (w fixed in M_obs and Wsim); extra (not registered; they make the misalignment and
cancer-cell-property effects testable against a null): e = a with phases aligned within patient (theta_K = theta_S); f = c with aligned phases;
g = a with K as strong as S (null of the cancer-cell property).
State size r_S, r_K calibrated (`--stage calibrate`) so that the pooled signed coherence of a single simulated compartment equals the A486 values.
Statistics: CCD (deltaccd reference, `paper/common/benchmark/ccd.py`; batched Spearman with bootstrap multiplicities), pooled over cohorts with patient weights,
90 % bootstrap over patients within cohorts; signed coherence C (A441, `clocksync.decompose.signed_coherence`) of the 14 genes, with 200 matched + 200
responsive companions (real non-clock genes; computed once per profile, noise-free mixing of the real K / S / W).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A539_mixing/scripts/a539_power.py --stage all --jobs 4
    python a539_power.py --check          (tiny sizes)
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
A401 = PAPER / "exploratory/A401_cancer_timekeeping"
sys.path.insert(0, str(A401 / "scripts"))
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "common/benchmark"))
import a401 as U  # noqa: E402
from ccd import reference  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import development as dev  # noqa: E402

OUT = HERE.parents[1] / "output"
BASE = U.BASE
GENES = list(BASE.genes)
G = len(GENES)
REF = reference()
CCD_IDX = [GENES.index(g) for g in REF.index]
IU = np.triu_indices(len(CCD_IDX), 1)
REFV = REF.to_numpy(float)[IU]
SEED = 539
MIN_S, MIN_PATIENTS = 30, 10
TARGET_C = {"K": 0.4399446, "S": 0.7830743}  # A486 score/tests.csv C_sum, 14 genes: cancer; S = mean of fibroblast (0.8479) and endothelial (0.7182)
PROFILES = ["S", "K", "M_obs", "M_fix", "M_shuf", "M_obs_shuf", "Wsim"]
SCEN = {"a": dict(K="circle", align=False, fixw=False), "b": dict(K="none", align=False, fixw=False),
        "c": dict(K="axis", align=False, fixw=False), "d": dict(K="circle", align=False, fixw=True),
        "e": dict(K="circle", align=True, fixw=False), "f": dict(K="axis", align=True, fixw=False),
        "g": dict(K="circle", align=False, fixw=False, equal=True)}
# scenarios that plant each effect (the others are its nulls). Composition: purity varies (all but d). Cancer-cell property: K differs from S in size
# (a, d, e: weaker state, as A486), in structure (b) or in shape (c, f); null g (K as strong as S, same shape). Misalignment: aligned phases and different shape (f).
PLANTS = {"composition": ["a", "b", "c", "e", "f", "g"], "misalignment": ["f"], "cancer_cell_property": ["a", "b", "c", "d", "e", "f"]}
NB = 500
log = lambda *a: print(time.strftime("%F %T"), *a, flush=True)  # noqa: E731


# ---- blindness guard -------------------------------------------------------------------------------------------------
_TOKEN = object()


class Sim:
    """Per cohort log fractions (patients x 14, column-centred) of each profile; built by `simulate` only."""
    def __init__(self, y: dict, token):
        if token is not _TOKEN:
            raise RuntimeError("Sim objects come from simulate() only: no statistic on real clock-gene counts (A539 blindness)")
        self.y = y


def _need(sim):
    if not isinstance(sim, Sim):
        raise RuntimeError("blindness guard: estimators take simulated clock genes only")


# ---- statistics ------------------------------------------------------------------------------------------------------
def ccd_boot(y: np.ndarray, m: np.ndarray) -> np.ndarray:
    """CCD of resamples. y: (n, 14) profile; m: (B, n) multiplicities of the patients in each resample (ones: the sample itself).
    Spearman by weighted Pearson of average ranks within the resample (ties = duplicates and equal values); 12-gene reference."""
    x = y[:, CCD_IDX]
    lt = (x[:, None, :] < x[None, :, :]).astype(np.float32)     # [j, i, g]: v_j < v_i
    eq = (x[:, None, :] == x[None, :, :]).astype(np.float32)
    m = m.astype(np.float32)
    r = np.einsum("bj,jig->big", m, lt) + (np.einsum("bj,jig->big", m, eq) + 1) / 2
    N = m.sum(1)[:, None]
    mean = np.einsum("bi,big->bg", m, r) / N
    cov = np.einsum("bi,big,bih->bgh", m, r, r) / N[..., None] - mean[:, :, None] * mean[:, None, :]
    sd = np.sqrt(np.maximum(np.einsum("bgg->bg", cov), 0))
    with np.errstate(invalid="ignore", divide="ignore"):
        cor = cov / (sd[:, :, None] * sd[:, None, :])
    return np.sqrt(np.nansum((REFV - cor[:, IU[0], IU[1]]) ** 2, axis=1))


def coherence(sim: Sim, cohorts, profile: str) -> float:
    _need(sim)
    return float(np.average([signed_coherence(sim.y[c.name][profile], BASE) for c in cohorts], weights=[c.n for c in cohorts]))


# ---- data ------------------------------------------------------------------------------------------------------------
class Cohort:
    """Real inputs of one cohort: depths, purities, and the REAL clock-gene counts (private: read only by `simulate`)."""
    def __init__(self, name, K, S, W, dK, dS, dW, w, genes_K, lm):
        self.name, self.n = name, len(w)
        self.dK, self.dS, self.dW, self.w, self.w0 = dK, dS, dW, w, float(np.median(w))
        self.lm = lm                     # log mean fraction of every gene (matching variable of the companions)
        self._cK, self._cS = K, S        # (n, 14) real counts: never touched outside simulate
        self.genes_K = genes_K
        self.R = np.eye(self.n) - 1.0 / self.n  # column centring within the cohort (= stratum)


def load_cohorts(check=False):
    P = pd.read_csv(OUT / "inventory/patients.csv")
    P = P[P.kept]
    cohorts, companion_src = [], {}
    pbs = {}
    for src in sorted(P.source.unique()):
        pbs[src] = pd.read_parquet(OUT / f"pseudobulks/pb_{src}.parquet").set_index(["donor", "unit"])
    for name, g in P.groupby("cohort"):
        pb = pbs[g.source.iloc[0]]
        if not set(GENES) <= set(pb.columns):
            log(f"{name}: clock genes missing, dropped")
            continue
        donors = list(g.donor)
        gcols = [c for c in pb.columns if c not in ("n_cells", "depth", "median_umi")]
        K = pb.xs("cancer", level="unit").reindex(donors)
        W = pb.xs("all", level="unit").reindex(donors)
        Ss = sum(pb.xs(u, level="unit").reindex(donors)[gcols].fillna(0) for u in ("fibroblast", "endothelial", "mural")
                 if u in pb.index.get_level_values("unit"))
        dS = g.depth_stroma.to_numpy(float)
        dK, dW, w = K.depth.to_numpy(float), W.depth.to_numpy(float), g.purity.to_numpy(float)
        lm = dev.log_mean(W[gcols], dW)
        c = Cohort(name, K[GENES].to_numpy(float), Ss[GENES].to_numpy(float), None, dK, dS, dW, w, gcols, lm)
        companion_src[name] = (K[gcols], Ss[gcols], W[gcols])
        cohorts.append(c)
        if check and len(cohorts) >= 4:
            break
    return cohorts, companion_src


# ---- simulation ------------------------------------------------------------------------------------------------------
def state(theta, kind, r, rng):
    z = np.zeros((len(theta), 2))
    if kind == "circle":
        z[:, 0], z[:, 1] = r * np.cos(theta), r * np.sin(theta)
    elif kind == "axis":  # one plane axis, same variance r^2 as the circle
        z[:, 0] = np.sqrt(2) * r * np.cos(theta)
    return z


def simulate(cohorts, scn: str, rS: float, rK: float, rng, single: str | None = None) -> Sim:
    """Sim of all cohorts. `single` ('S' or 'K'): only that compartment (calibration)."""
    sc = SCEN[scn]
    y = {}
    for c in cohorts:
        n = c.n
        perm = lambda f: f[rng.permuted(np.tile(np.arange(n), (G, 1)), axis=1).T, np.arange(G)]  # noqa: E731  independent permutation per gene
        fK = perm(np.maximum(c._cK, 0.5) / c.dK[:, None])
        fS = perm(np.maximum(c._cS, 0.5) / c.dS[:, None])
        thS = rng.uniform(0, 2 * np.pi, n)
        thK = thS if sc["align"] else rng.uniform(0, 2 * np.pi, n)
        fS1 = fS * np.exp(state(thS, "circle", rS, rng) @ BASE.X.T)
        fK1 = fK * np.exp(state(thK, sc["K"], rK, rng) @ BASE.X.T)
        cS, cK = rng.binomial(c.dS.astype(np.int64)[:, None], np.minimum(fS1, 1)), rng.binomial(c.dK.astype(np.int64)[:, None], np.minimum(fK1, 1))
        lg = lambda v: np.log(v)  # noqa: E731
        yy = {"S": lg((cS + 0.5) / c.dS[:, None]), "K": lg((cK + 0.5) / c.dK[:, None])}
        if single is None:
            hK, hS = cK / c.dK[:, None], cS / c.dS[:, None]
            w = np.full(n, c.w0) if sc["fixw"] else c.w
            pi = rng.permutation(n)
            pi = pi[(np.argsort(pi) + 1) % n]                 # derangement: each patient gets another patient's K
            eps = (0.5 / c.dW)[:, None]
            mix = lambda wv, hk: lg(wv[:, None] * hk + (1 - wv[:, None]) * hS + eps)  # noqa: E731
            wf = np.full(n, c.w0)
            yy["M_obs"], yy["M_fix"] = mix(w, hK), mix(wf, hK)
            yy["M_shuf"], yy["M_obs_shuf"] = mix(wf, hK[pi]), mix(w, hK[pi])
            cW = rng.binomial(c.dW.astype(np.int64)[:, None], np.minimum(w[:, None] * fK1 + (1 - w[:, None]) * fS1, 1))
            yy["Wsim"] = lg((cW + 0.5) / c.dW[:, None])
        y[c.name] = {k: c.R @ v for k, v in yy.items()}
    return Sim(y, _TOKEN)


# ---- calibration -----------------------------------------------------------------------------------------------------
_C: dict = {}


def cal_task(t):
    comp, r, rep = t
    limit_threads(1)
    rng = np.random.default_rng([SEED, 1, int(r * 1000), rep, comp == "K"])
    sim = simulate(_C["cohorts"], "a", r if comp == "S" else 0.0, r if comp == "K" else 0.0, rng, single=comp)
    return comp, r, coherence(sim, _C["cohorts"], comp)


def stage_calibrate(cohorts, jobs, reps=8):
    grid = np.round(np.arange(0.2, 4.01, 0.2), 2)
    _C["cohorts"] = cohorts
    tasks = [(c, r, k) for c in ("S", "K") for r in grid for k in range(reps)]
    with Pool(jobs) as p:
        res = p.map(cal_task, tasks, chunksize=4)
    T = pd.DataFrame(res, columns=["comp", "r", "C"])
    cal = T.groupby(["comp", "r"]).C.agg(["mean", "std"]).reset_index()
    rows = []
    for comp, t in cal.groupby("comp"):
        r = float(np.interp(TARGET_C[comp], np.maximum.accumulate(t["mean"].to_numpy()), t.r.to_numpy()))
        rows.append(dict(comp=comp, target_C=TARGET_C[comp], r=r))
    cal.to_csv(OUT / "power/calibration_grid.csv", index=False)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "power/calibration.csv", index=False)
    log("calibration\n" + R.to_string(index=False) + "\n" + cal.pivot(index="r", columns="comp", values="mean").round(3).to_string())
    return dict(zip(R.comp, R.r))


# ---- companions (real non-clock genes) -------------------------------------------------------------------------------
def companions(cohorts, src, n_set, jobs_rng):
    """Pooled C of 2 x n_set pseudo gene sets for every profile; real K, S, W non-clock genes, noise-free mixing as in the real analysis."""
    rows = []
    for f, fam in enumerate(("matched", "responsive")):
        per = {p: [] for p in PROFILES}
        wts = []
        for k, c in enumerate(cohorts):
            K, Ss, W = src[c.name]
            rng = np.random.default_rng([SEED, 2, f, k])
            sets = pseudo_waveforms(c.lm, n_set, rng, BASE, fam)
            n = c.n
            pi = rng.permutation(n)
            pi = pi[(np.argsort(pi) + 1) % n]
            wf, w = np.full(n, c.w0), c.w
            wts.append(n)
            for j, wv in enumerate(sets):
                ge = list(wv.genes)
                cK, cS, cW = K[ge].to_numpy(float), Ss[ge].to_numpy(float), W[ge].to_numpy(float)
                hK, hS = cK / c.dK[:, None], cS / c.dS[:, None]
                eps = (0.5 / c.dW)[:, None]
                mix = lambda wv_, hk: np.log(wv_[:, None] * hk + (1 - wv_[:, None]) * hS + eps)  # noqa: E731
                ys = {"S": np.log((cS + .5) / c.dS[:, None]), "K": np.log((cK + .5) / c.dK[:, None]), "M_obs": mix(w, hK), "M_fix": mix(wf, hK),
                      "M_shuf": mix(wf, hK[pi]), "M_obs_shuf": mix(w, hK[pi]), "Wsim": np.log((cW + .5) / c.dW[:, None])}
                if j == 0:
                    for p in PROFILES:
                        per[p].append([])
                for p in PROFILES:
                    per[p][-1].append(signed_coherence(c.R @ ys[p], wv))
        for p in PROFILES:
            M = np.array(per[p])  # cohorts x sets
            for j, v in enumerate(np.average(M, axis=0, weights=wts)):
                rows.append(dict(profile=p, family=fam, set=j, C=float(v)))
    T = pd.DataFrame(rows)
    q = T.groupby(["profile", "family"]).C.quantile(0.95).reset_index().groupby("profile").C.max()
    return T, q.to_dict()


# ---- replicates ------------------------------------------------------------------------------------------------------
_S: dict = {}


def effect_rows(sim: Sim, cohorts, rng, nb):
    _need(sim)
    wts = np.array([c.n for c in cohorts], float)
    pt = {p: 0.0 for p in PROFILES}
    bs = {p: np.zeros(nb) for p in PROFILES}
    for c in cohorts:
        m = rng.multinomial(c.n, np.full(c.n, 1.0 / c.n), size=nb)
        for p in PROFILES:
            both = ccd_boot(sim.y[c.name][p], np.vstack([np.ones((1, c.n)), m]))
            pt[p] += c.n * both[0] / wts.sum()
            bs[p] += c.n * both[1:] / wts.sum()
    eff = {"composition": ("M_obs", "M_fix"), "misalignment": ("M_shuf", "M_fix"), "cancer_cell_property": ("K", "S"),
           "W_minus_S": ("Wsim", "S"), "W_minus_K": ("Wsim", "K"), "W_minus_Mobs": ("Wsim", "M_obs")}
    out = {}
    for k, (a, b) in eff.items():
        d = bs[a] - bs[b]
        out[k] = (pt[a] - pt[b], np.quantile(d, 0.05), np.quantile(d, 0.95))
    return pt, out


def rep_task(t):
    scn, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([SEED, 3, list(SCEN).index(scn), rep])
    cohorts = _S["cohorts"]
    rK = 0.0 if SCEN[scn]["K"] == "none" else _S["rS"] if SCEN[scn].get("equal") else _S["rK"]
    sim = simulate(cohorts, scn, _S["rS"], rK, rng)
    pt, eff = effect_rows(sim, cohorts, rng, _S["nb"])
    row = dict(scenario=scn, rep=rep)
    for p in PROFILES:
        row[f"CCD_{p}"] = pt[p]
        c = coherence(sim, cohorts, p)
        row[f"C_{p}"] = c
        row[f"Cpass_{p}"] = bool(c > _S["q95"][p])
    for k, (e, lo, hi) in eff.items():
        row[f"{k}_est"], row[f"{k}_lo"], row[f"{k}_hi"] = e, lo, hi
        row[f"{k}_pass"] = bool(lo > 0)
    return row


def stage_power(cohorts, src, args, r):
    T, q95 = companions(cohorts, src, args.n_set, None)
    T.to_csv(OUT / "power/companions.csv", index=False)
    pd.Series(q95, name="q95").to_csv(OUT / "power/companion_q95.csv")
    log("companion q95 (max of families)", {k: round(v, 3) for k, v in q95.items()})
    _S.update(cohorts=cohorts, rS=r["S"], rK=r["K"], q95=q95, nb=args.nb)
    tasks = [(s, i) for i in range(args.reps) for s in SCEN]
    t0 = time.time()
    rows = []
    with Pool(args.jobs) as p:
        for j, row in enumerate(p.imap_unordered(rep_task, tasks, chunksize=1)):
            rows.append(row)
            if (j + 1) % 20 == 0:
                log(f"{j + 1} / {len(tasks)} replicates ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(rows).sort_values(["scenario", "rep"])
    R.to_csv(OUT / "power/replicates.csv", index=False)
    eff = ["composition", "misalignment", "cancer_cell_property", "W_minus_S", "W_minus_K", "W_minus_Mobs"]
    agg = {f"{e}_pass": (f"{e}_pass", "mean") for e in eff}
    agg.update({f"{e}_est": (f"{e}_est", "mean") for e in eff})
    agg.update({f"CCD_{p}": (f"CCD_{p}", "mean") for p in PROFILES})
    agg.update({f"C_{p}": (f"C_{p}", "mean") for p in PROFILES})
    agg.update({f"Cpass_{p}": (f"Cpass_{p}", "mean") for p in PROFILES})
    agg["reps"] = ("rep", "size")
    Pw = R.groupby("scenario").agg(**agg).reset_index()
    Pw.to_csv(OUT / "power/power.csv", index=False)
    dec = []
    for e, pl in PLANTS.items():
        p_in = Pw[Pw.scenario.isin(pl)].set_index("scenario")[f"{e}_pass"]
        p_out = Pw[~Pw.scenario.isin(pl)].set_index("scenario")[f"{e}_pass"]
        dec.append(dict(effect=e, planted_in=",".join(pl), min_pass_planted=p_in.min(), null_in=",".join(p_out.index), max_pass_null=p_out.max(),
                        decidable=bool(p_in.min() >= 0.8 and p_out.max() <= 0.1)))
    D = pd.DataFrame(dec)
    D.to_csv(OUT / "power/decision.csv", index=False)
    pd.set_option("display.width", 250)
    log("power\n" + Pw.round(3).T.to_string() + "\ndecision\n" + D.round(3).to_string(index=False))
    return Pw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["calibrate", "power", "all"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--nb", type=int, default=NB)
    ap.add_argument("--n-set", type=int, default=200)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    (OUT / "power").mkdir(parents=True, exist_ok=True)
    if a.check:
        a.reps, a.nb, a.n_set = 2, 50, 10
    t0 = time.time()
    cohorts, src = load_cohorts(a.check)
    log(f"{len(cohorts)} cohorts, {sum(c.n for c in cohorts)} patients ({(time.time() - t0):.0f}s)")
    r = stage_calibrate(cohorts, a.jobs, 2 if a.check else 12) if a.stage in ("calibrate", "all") else dict(pd.read_csv(OUT / "power/calibration.csv")[["comp", "r"]].values)
    if a.stage in ("power", "all"):
        stage_power(cohorts, src, a, r)
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
