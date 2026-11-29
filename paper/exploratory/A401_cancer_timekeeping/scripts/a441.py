"""A441 (registered in paper/docs/registered_experiments.md, "A441"): is the unaligned clock-gene variation of cancer cells
clock-shaped?  Single-compartment signed coherence C (`common.development`) of the cancer-cell pseudobulk (`U.MALT`) of the
patients of each cancer, beside the tumour fibroblasts (`tumour:fibroblast`, positive control).

Units: the A401 pooled single-cell tumour table (`a401.pool_sources`, cancer labels, deduplication as A410); per cancer the
pseudobulks of all malignant / epithelial cells (>= 50 cells) of every patient with >= 1 stromal anchor (the pool's
rule). Cancers with >= 10 patients enter. Adjustment: one-hot cohort x chemistry stratum (`adjust`), permutations within stratum.

  power  BLIND to the clock genes of the real cancer-cell and fibroblast pseudobulks: counts, companion (non-clock gene)
         C distributions on the real data, and simulations on real data whose clock genes are first permuted independently
         across patients within stratum (+ a clock of uniform random phase, GTEx adult amplitudes x s, Poisson-thinned).
         The real clock-gene C of a unit is never computed in this stage.      -> output/a441/power/
           patients.csv  companions.csv  power.csv  decision.csv
  score  H441.1 / H441.0 (pooled C, patient-weighted over entered cancers, same permutation index in every cancer,
         companion set j combined with the same weights), per cancer, core loop, leave-one-gene-out range, stromal-ambient
         sensitivity, clock-plane geometry.  NOT TO BE RUN before the power note is written.      -> output/a441/score/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a441.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a401 as U  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import development as dev  # noqa: E402

OUT = U.OUT / "a441"
MALT, FIB, BASE, CORE, META = U.MALT, "tumour:fibroblast", U.BASE, U.CORE, U.META
SEED = 441
MIN_PATIENTS = 10
N_SET = 200
N_REP = 200
N_PERM_SCORE = 10_000
N_PERM_SIM = 500  # permutations per simulated replicate (p resolution 1/501; the registration fixes none for the power stage)
SCALES = (0.0, 0.25, 0.5, 0.75, 1.0)
SCENARIOS = [("s", s) for s in SCALES] + [("Dpsi", np.nan), ("Dpsi1", np.nan)]  # Dpsi1: A441 amendment, total variance psi
AMBIENT = ["COL1A1", "COL1A2", "COL3A1", "DCN", "PECAM1", "VWF", "PTPRC"]
log = U.log


# ---- data ---------------------------------------------------------------------------------------------------------------

def load_units(args):
    """{cancer: {'mal': frame, 'fib': frame}} of the pooled table (cached in output/a441/cache[_smoke]) and the donor table."""
    cache = OUT / ("cache_smoke" if args.smoke else "cache")
    if (cache / "donors.csv").exists():
        donors = pd.read_csv(cache / "donors.csv")
        units = {}
        for c in sorted(donors.cancer.unique()):
            f = {k: pd.read_parquet(cache / f"{k}_{c}.parquet") for k in ("mal", "fib") if (cache / f"{k}_{c}.parquet").exists()}
            units[c] = f
        log(f"cache: {len(units)} cancers")
        return units, donors
    cache.mkdir(parents=True, exist_ok=True)
    frames, donors, _ = U.pool_sources(args, cache)
    from joblib.externals.loky import get_reusable_executor
    get_reusable_executor().shutdown(wait=True)
    donors = donors[donors.cancer.notna()].reset_index(drop=True)
    units = {}
    for c in sorted(donors.cancer.unique()):
        ids = set(donors[donors.cancer == c].donor)
        out = {}
        for k, comp in (("mal", MALT), ("fib", FIB)):
            parts = [f[f.donor.isin(ids) & (f.compartment == comp)] for f in frames.values()]
            parts = [p for p in parts if len(p)]
            if parts:
                out[k] = pd.concat(parts, join="inner", ignore_index=True)
                out[k].to_parquet(cache / f"{k}_{c}.parquet")
        units[c] = out
    donors.to_csv(cache / "donors.csv", index=False)
    frames.clear()
    return units, donors


class Unit:
    """One compartment of one cancer: clock-gene-free machinery (counts, depth, strata, residualiser)."""

    def __init__(self, G: pd.DataFrame, extra: np.ndarray | None = None):
        assert G.donor.is_unique
        self.n = len(G)
        self.G = G.reset_index(drop=True)
        self.depth = self.G.depth.to_numpy(float)
        self.stratum = self.G.stratum.astype(str).to_numpy()
        codes = pd.factorize(self.stratum)[0]
        self.codes = codes
        self.groups = [np.flatnonzero(codes == k) for k in range(codes.max() + 1)]
        self.base = np.argsort(codes, kind="stable")
        Z = pd.get_dummies(pd.Series(self.stratum), drop_first=True).to_numpy(float).reshape(self.n, -1)
        if extra is not None:
            extra = np.asarray(extra, float).reshape(self.n, -1)
            Z = np.column_stack([Z, extra - extra.mean(0)])
        Z = Z[:, np.ptp(Z, 0) > 0] if Z.size else Z
        M = np.column_stack([np.ones(self.n), Z])
        self.k = M.shape[1]
        self.R = np.eye(self.n) - M @ np.linalg.pinv(M)  # residual maker (intercept in M: centred columns)

    def counts(self, genes) -> np.ndarray:
        return self.G[list(genes)].to_numpy(float)

    def adjusted(self, counts: np.ndarray) -> np.ndarray:
        """Residualised log fractions (`development.adjust` then `_y`, in one step)."""
        return self.R @ np.log((counts + 0.5) / self.depth[:, None])

    def log_mean(self) -> pd.Series:
        genes = [c for c in self.G.columns if c not in META]
        return dev.log_mean(self.G[genes], self.depth)

    def perm_null(self, y, wf, n_perm, rng) -> np.ndarray:
        """C of `n_perm` per-gene permutations of the rows of y within stratum."""
        G = y.shape[1]
        cols = np.arange(G)
        out = np.empty(n_perm)
        for i in range(n_perm):
            pos = np.argsort(self.codes[:, None] + rng.random((self.n, G)), axis=0)
            idx = np.empty_like(pos)
            idx[self.base] = pos
            out[i] = signed_coherence(y[idx, cols], wf)
        return out

    def companions(self, wf, kind, rng) -> np.ndarray:
        """C of the pseudo waveforms (non-clock genes) of one family on this unit."""
        ws = pseudo_waveforms(self.log_mean(), N_SET, rng, wf, kind)
        return np.array([signed_coherence(self.adjusted(self.counts(w.genes)), w) for w in ws])


def pooled(vals: list[np.ndarray], w: np.ndarray) -> np.ndarray:
    return sum(wi * v for wi, v in zip(w, vals)) / w.sum()


def pval(obs, null):
    return float((1 + np.sum(np.asarray(null) >= obs)) / (1 + len(null)))


# ---- power --------------------------------------------------------------------------------------------------------------

_S = {}


def simulate_counts(u: Unit, scenario, scale, psi, rng, wf=BASE) -> np.ndarray:
    """Clock-gene counts of the unit's patients: log fraction of each gene permuted across patients within stratum, then a
    clock of uniform random phase per patient with the waveform's amplitudes x `scale` (scenario 's'; radius sqrt(2 psi)
    for 'Dpsi', whose in-plane variance is psi per axis) and binomial (Poisson) thinning of the counts."""
    frac = u.counts(wf.genes) / u.depth[:, None]
    G = frac.shape[1]
    pos = np.argsort(u.codes[:, None] + rng.random((u.n, G)), axis=0)
    idx = np.empty_like(pos)
    idx[u.base] = pos
    perm = np.round(frac[idx, np.arange(G)] * u.depth[:, None])
    r = np.sqrt(2 * psi) if scenario == "Dpsi" else np.sqrt(psi) if scenario == "Dpsi1" else scale
    if r == 0:
        return perm
    phi = rng.uniform(0, 2 * np.pi, u.n)
    return thin_clock(perm, wf.X, r * np.column_stack([np.cos(phi), np.sin(phi)]), rng)


def sim_task(t):
    """One replicate of one scenario over all cancers: per-cancer and pooled C, p, and pass flags."""
    si, rep = t
    scenario, scale = SCENARIOS[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S
    cs_, Cs, nulls = S["cancers"], [], []
    rows = []
    for k, c in enumerate(cs_):
        u = S["units"][c]
        rng = np.random.default_rng([SEED, 5, si, rep, k])
        y = u.adjusted(simulate_counts(u, scenario, scale, S["psi"][c], rng))
        C = signed_coherence(y, BASE)
        nul = u.perm_null(y, BASE, N_PERM_SIM, np.random.default_rng([SEED, 6, si, rep, k]))
        Cs.append(C)
        nulls.append(nul)
        q = S["q95"][c]
        rows.append(dict(cancer=c, scenario=scenario, scale=scale, rep=rep, C=C, p=pval(C, nul),
                         above_q95=bool(C > q["matched"] and C > q["responsive"])))
    w = S["w"]
    Cp, nulp = float(pooled(Cs, w)), pooled(nulls, w)
    p = pval(Cp, nulp)
    rows.append(dict(cancer="pooled", scenario=scenario, scale=scale, rep=rep, C=Cp, p=p,
                     above_q95=bool(Cp > S["pq95"]["matched"] and Cp > S["pq95"]["responsive"])))
    return rows


def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    units, donors = load_units(args)
    dec = pd.read_csv(U.OUT / "a440" / "decomposition.csv")
    # patients.csv: counts only
    prow = []
    for c, f in units.items():
        m, fb = f.get("mal"), f.get("fib")
        prow.append(dict(cancer=c, n_cancer_cells=0 if m is None else m.donor.nunique(),
                         n_fibroblast=0 if fb is None else fb.donor.nunique(),
                         n_both=0 if (m is None or fb is None) else len(set(m.donor) & set(fb.donor)),
                         cohorts=0 if m is None else m.donor.str.split("|").str[0].nunique(),
                         strata_cancer_cells=0 if m is None else m.stratum.nunique(),
                         strata_fibroblast=0 if fb is None else fb.stratum.nunique(),
                         median_cells_cancer=np.nan if m is None else float(m.n_cells.median()),
                         median_depth_cancer=np.nan if m is None else float(m.depth.median())))
    P = pd.DataFrame(prow)
    mn = 5 if args.smoke else MIN_PATIENTS
    P["enters_cancer_cells"] = P.n_cancer_cells >= mn
    P["enters_fibroblast"] = P.n_fibroblast >= mn
    P = P.sort_values("n_cancer_cells", ascending=False)
    P.to_csv(out / "patients.csv", index=False)
    log("patients\n" + P.to_string(index=False))
    cancers = sorted(P[P.enters_cancer_cells].cancer)
    if args.only:
        cancers = [c for c in cancers if c in args.only]
    fcancers = sorted(P[P.enters_fibroblast].cancer)
    if args.only:
        fcancers = [c for c in fcancers if c in args.only]
    # companions on the real data (non-clock genes only)
    crow, comp = [], {}
    for name, key, cl in () if args.scenario else (("cancer_cells", "mal", cancers), ("fibroblast", "fib", fcancers)):
        w = np.array([units[c][key].donor.nunique() for c in cl], float)
        per = {kind: [] for kind in ("matched", "responsive")}
        for c in cl:
            k = sorted(units).index(c)  # index in the sorted list of all cancers (seed [441, k, ...])
            u = Unit(units[c][key])
            for j, kind in enumerate(("matched", "responsive"), 1):
                v = u.companions(BASE, kind, np.random.default_rng([SEED, k, j]))
                per[kind].append(v)
                crow.append(dict(unit=name, cancer=c, family=kind, n=u.n, n_sets=len(v), median=np.median(v), q05=np.quantile(v, .05),
                                 q95=np.quantile(v, .95), max=v.max()))
        for kind, v in per.items():
            pv = pooled(v, w)
            crow.append(dict(unit=name, cancer="pooled", family=kind, n=int(w.sum()), n_sets=len(pv), median=np.median(pv),
                             q05=np.quantile(pv, .05), q95=np.quantile(pv, .95), max=pv.max()))
            comp[(name, kind)] = float(np.quantile(pv, .95))
        log(f"companions {name}: {len(cl)} cancers, {(time.time() - t0) / 60:.1f} min")
    if args.scenario:  # amendment rerun: thresholds of the registered power run (companions.csv, same seeds)
        Cm = pd.read_csv(out / "companions.csv")
        comp = {(u, f): float(Cm[(Cm.unit == u) & (Cm.cancer == "pooled") & (Cm.family == f)].q95.iloc[0])
                for u in ("cancer_cells", "fibroblast") for f in ("matched", "responsive")}
    else:
        Cm = pd.DataFrame(crow)
        Cm.to_csv(out / "companions.csv", index=False)
    log("companions\n" + Cm[Cm.cancer == "pooled"].round(4).to_string(index=False))
    q95 = {c: dict(matched=float(Cm[(Cm.unit == "cancer_cells") & (Cm.cancer == c) & (Cm.family == "matched")].q95.iloc[0]),
                   responsive=float(Cm[(Cm.unit == "cancer_cells") & (Cm.cancer == c) & (Cm.family == "responsive")].q95.iloc[0]))
           for c in cancers}
    # A440 psi of the cancer cells (mean of the c_HIGH and c_LOW halves; no unsplit row exists)
    d = dec[dec.compartment.isin(["cancer_cells_c_HIGH", "cancer_cells_c_LOW"])].groupby("cancer").psi.mean()
    psi = {c: float(d.get(c, np.nan)) for c in cancers}
    fallback = float(np.nanmedian(list(psi.values())))
    missing = [c for c in cancers if not np.isfinite(psi[c])]
    psi = {c: (v if np.isfinite(v) else fallback) for c, v in psi.items()}
    log(f"psi (A440, mean of halves): { {c: round(v, 2) for c, v in psi.items()} }; no A440 row for {missing} -> median {fallback:.2f}")
    pd.DataFrame([dict(cancer=c, psi=psi[c], from_a440=c not in missing) for c in cancers]).to_csv(out / "psi_used.csv", index=False)
    # simulations
    uu = {c: Unit(units[c]["mal"]) for c in cancers}
    _S.update(cancers=cancers, units=uu, psi=psi, q95=q95, w=np.array([uu[c].n for c in cancers], float),
              pq95=dict(matched=comp[("cancer_cells", "matched")], responsive=comp[("cancer_cells", "responsive")]))
    n_rep = 4 if args.smoke else N_REP
    keep = [i for i, (a, _) in enumerate(SCENARIOS) if (a == args.scenario if args.scenario else a != "Dpsi1")]
    tasks = [(si, r) for r in range(n_rep) for si in keep]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=1)):
            res += r
            if (i + 1) % 20 == 0 or i + 1 == len(tasks):
                log(f"simulations {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(res)
    R["pass"] = (R.p < 0.05) & R.above_q95
    R["scenario"] = np.where(R.scenario == "s", "s=" + R.scale.astype(str), R.scenario.replace({"Dpsi": "D-psi", "Dpsi1": "D-psi1"}))
    R.to_csv(out / ("replicates_dpsi1.csv" if args.scenario else "replicates.csv"), index=False)
    Pw = R.groupby(["cancer", "scenario"]).agg(n_rep=("rep", "size"), mean_C=("C", "mean"), p_lt_05=("p", lambda x: (x < .05).mean()),
                                              above_q95=("above_q95", "mean"), pass_rate=("pass", "mean")).reset_index()
    Pw["n_patients"] = Pw.cancer.map({**{c: uu[c].n for c in cancers}, "pooled": int(_S["w"].sum())})
    if args.scenario:
        Pw.to_csv(out / "power_dpsi1.csv", index=False)
        D = pd.read_csv(out / "decision.csv")
        D["pooled_pass_dpsi1"] = float(Pw[Pw.cancer == "pooled"].pass_rate.iloc[0])
        D["h441_1_scored_s0_5_rule"] = D.h441_1_scored
        D["h441_1_scored"] = bool(D.pooled_pass_dpsi1.iloc[0] >= 0.8)
        D.to_csv(out / "decision.csv", index=False)
        log("power dpsi1\n" + Pw.round(3).to_string(index=False) + "\n" + D.T.to_string())
        log(f"done {(time.time() - t0) / 60:.1f} min")
        return
    Pw.to_csv(out / "power.csv", index=False)
    pool_ = Pw[Pw.cancer == "pooled"].set_index("scenario")
    at = pool_.loc["s=0.5", "pass_rate"]
    D = pd.DataFrame([dict(pooled_pass_s0_5=at, h441_1_scored=bool(at >= 0.8), type1_pass_s0=pool_.loc["s=0.0", "pass_rate"],
                           type1_p_lt_05_s0=pool_.loc["s=0.0", "p_lt_05"], pooled_pass_s0_25=pool_.loc["s=0.25", "pass_rate"],
                           pooled_pass_s0_75=pool_.loc["s=0.75", "pass_rate"], pooled_pass_s1=pool_.loc["s=1.0", "pass_rate"],
                           pooled_pass_dpsi=pool_.loc["D-psi", "pass_rate"], n_cancers=len(cancers), n_patients=int(_S["w"].sum()),
                           n_rep=n_rep, n_perm_per_replicate=N_PERM_SIM)])
    D.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("power\n" + Pw.round(3).to_string(index=False) + "\ndecision\n" + D.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


# ---- score (written, not run) ------------------------------------------------------------------------------------------

def unit_arrays(u: Unit, wf, k: int, n_perm: int, logo: bool = True, seed=None) -> dict:
    """Observed C, within-stratum permutation null, companion C of both families and the leave-one-gene-out range
    of one unit; seeds [441, k, 0 / 1 / 2] as `development.l1_test`."""
    seed = seed or [SEED, k]
    y = u.adjusted(u.counts(wf.genes))
    C = signed_coherence(y, wf)
    d = dict(C=C, null=u.perm_null(y, wf, n_perm, np.random.default_rng([*seed, 0])), n=u.n)
    for j, kind in enumerate(("matched", "responsive"), 1):
        d[kind] = u.companions(wf, kind, np.random.default_rng([*seed, j]))
    if logo:
        lo = {g: signed_coherence(u.adjusted(u.counts(wf.drop([g]).genes)), wf.drop([g])) for g in wf.genes}
        d["logo_min"], d["logo_max"], d["logo_min_gene"] = min(lo.values()), max(lo.values()), min(lo, key=lo.get)
    return d


def pooled_test(arr: dict, cancers: list[str]) -> dict:
    w = np.array([arr[c]["n"] for c in cancers], float)
    C = float(sum(wi * arr[c]["C"] for wi, c in zip(w, cancers)) / w.sum())
    row = dict(n_cancers=len(cancers), patients=int(w.sum()), C=C, p=pval(C, pooled([arr[c]["null"] for c in cancers], w)))
    for kind in ("matched", "responsive"):
        v = pooled([arr[c][kind] for c in cancers], w)
        row.update({f"{kind}_q95": float(np.quantile(v, .95)), f"{kind}_pct": float(100 * np.mean(v < C))})
    row["clock_specific"] = bool(C > row["matched_q95"] and C > row["responsive_q95"])
    row["pass"] = bool(row["p"] < 0.05 and row["clock_specific"])
    return row


def scramble(G: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Code check: every clock gene permuted independently across patients within stratum (no real clock structure left)."""
    G = G.copy()
    rng = np.random.default_rng([SEED, 8, seed])
    for _, ix in G.groupby("stratum").indices.items():
        for g in BASE.genes:
            G.iloc[ix, G.columns.get_loc(g)] = G[g].to_numpy()[rng.permutation(ix)]
    return G


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    pw = pd.read_csv(OUT / "power" / "decision.csv")
    scored = bool(pw.h441_1_scored.iloc[0])
    units, _ = load_units(args)
    if args.check:  # clock genes scrambled before any statistic; few permutations
        global N_PERM_SCORE
        N_PERM_SCORE = 200
        units = {c: {k: scramble(g, i) for k, g in f.items()} for i, (c, f) in enumerate(units.items())}
    P = pd.read_csv(OUT / "power" / "patients.csv")
    allc = sorted(units)
    t0 = time.time()
    res = {}
    for name, key, flag in (("cancer_cells", "mal", "enters_cancer_cells"), ("fibroblast", "fib", "enters_fibroblast")):
        cl = sorted(P[P[flag]].cancer)
        for rd, wf in (("14", BASE), ("core", CORE)):
            for c in cl:
                res[(name, rd, "plain", c)] = unit_arrays(Unit(units[c][key]), wf, allc.index(c), N_PERM_SCORE, logo=rd == "14")
                log(f"{name} {rd} {c} C={res[(name, rd, 'plain', c)]['C']:.3f} ({(time.time() - t0) / 60:.1f} min)")
        if name == "cancer_cells":  # stromal-ambient sensitivity: log summed counts of stromal markers over depth
            for c in cl:
                G = units[c][key]
                amb = np.log((G[[g for g in AMBIENT if g in G]].sum(axis=1).to_numpy(float) + 0.5) / G.depth.to_numpy(float))
                res[(name, "14", "ambient", c)] = unit_arrays(Unit(G, extra=amb), BASE, allc.index(c), N_PERM_SCORE, logo=False)
    rows, per = [], []
    for (name, rd, cov) in sorted({k[:3] for k in res}):
        cl = sorted(c for (n_, r_, v_, c) in res if (n_, r_, v_) == (name, rd, cov))
        arr = {c: res[(name, rd, cov, c)] for c in cl}
        hyp = {"cancer_cells": "H441.1" if scored else "descriptive (power)", "fibroblast": "H441.0"}[name] if (rd, cov) == ("14", "plain") else \
            f"{name} {rd} {cov} (descriptive)"
        rows.append(dict(hypothesis=hyp, unit=name, readout=rd, covariate=cov, **pooled_test(arr, cl)))
        for c in cl:
            a = arr[c]
            per.append(dict(unit=name, readout=rd, covariate=cov, cancer=c, n=a["n"], C=a["C"], p=pval(a["C"], a["null"]),
                            matched_q95=np.quantile(a["matched"], .95), matched_pct=100 * np.mean(a["matched"] < a["C"]),
                            responsive_q95=np.quantile(a["responsive"], .95), responsive_pct=100 * np.mean(a["responsive"] < a["C"]),
                            logo_min=a.get("logo_min"), logo_max=a.get("logo_max"), logo_min_gene=a.get("logo_min_gene"),
                            flag="LUAD: cancer cells aligned (A440)" if c == "LUAD" else ""))
    T, Pc = pd.DataFrame(rows), pd.DataFrame(per)
    ratio = Pc[(Pc.readout == "14") & (Pc.covariate == "plain")].pivot(index="cancer", columns="unit", values="C")
    if {"cancer_cells", "fibroblast"} <= set(ratio.columns):
        ratio["C_cancer_over_C_fibroblast"] = ratio.cancer_cells / ratio.fibroblast
        ratio.to_csv(out / "c_ratio.csv")
    T.to_csv(out / "tests.csv", index=False)
    Pc.to_csv(out / "per_cancer.csv", index=False)
    try:  # clock-plane geometry of cancer-cell states (A340 iota, descriptive, no reference test)
        sys.path.insert(0, str(PAPER / "exploratory/A340_fetal_geometry/scripts"))
        from power_a340 import iota
        g = []
        for c in sorted(P[P.enters_cancer_cells].cancer):
            u = Unit(units[c]["mal"])
            Z = pd.get_dummies(pd.Series(u.stratum), drop_first=True).to_numpy(float).reshape(u.n, -1)
            g.append(dict(cancer=c, n=u.n, iota=iota(u.counts(BASE.genes), u.depth, Z, BASE, u.G.donor.str.split("|").str[0].to_numpy())))
        pd.DataFrame(g).to_csv(out / "geometry.csv", index=False)
    except Exception as e:  # noqa: BLE001
        log(f"geometry not computed: {type(e).__name__}: {e}")
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("tests\n" + T.round(4).to_string(index=False) + "\nper cancer\n" + Pc.round(3).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


# ---- resid: post hoc check, host state appended to the covariates ------------------------------------------------------------

def load_anchors(args) -> pd.DataFrame:
    """Stromal anchor rows (14 clock genes) of every cancer's patients, cached in output/a441/cache[_smoke]/anchors.parquet."""
    cache = OUT / ("cache_smoke" if args.smoke else "cache")
    f = cache / "anchors.parquet"
    if f.exists():
        return pd.read_parquet(f)
    frames, donors, _ = U.pool_sources(args, cache)
    from joblib.externals.loky import get_reusable_executor
    get_reusable_executor().shutdown(wait=True)
    cancer_of = donors.set_index("donor").cancer
    A = pd.concat([x[x.compartment.isin(U.ANCH)][META + list(BASE.genes)] for x in frames.values()], ignore_index=True)
    A["cancer"] = A.donor.map(cancer_of)
    A = A[A.cancer.notna()].reset_index(drop=True)
    A.to_parquet(f)
    return A


def host_states(A: pd.DataFrame, c: str) -> dict:
    """Host posterior means (complex f, `Dataset.host`) of cancer c: {'full': all anchor classes with >= 5 patients (the A401
    host, for cancer cells), 'loo': without fibroblasts (for tumour fibroblasts)}; None where < 2 classes."""
    Gc = A[A.cancer == c]
    classes = [a for a in U.ANCH if Gc[Gc.compartment == a].donor.nunique() >= 5]
    out = {}
    if len(classes) < 2:
        return out
    tab = Gc[Gc.compartment.isin(classes)][META + list(BASE.genes)].reset_index(drop=True)
    import clocksync as cs
    ds = cs.Dataset(tab, anchors=classes, waveform=BASE, mixed_strata=True)
    out["full"] = ds.host()
    loo = [a for a in classes if a != FIB]
    if FIB in classes and len(loo) >= 2:
        out["loo"] = ds.host(anchors=loo)
    elif FIB not in classes:
        out["loo"] = out["full"]  # fibroblasts were not an anchor: the host is already free of them
    return out


def stage_resid(args):
    out = OUT / ("resid_check" if args.check else "resid")
    out.mkdir(parents=True, exist_ok=True)
    global N_PERM_SCORE
    if args.check:
        N_PERM_SCORE = 200
    t0 = time.time()
    units, _ = load_units(args)
    A = load_anchors(args)
    allc = sorted(units)
    if args.check:
        units = {c: {k: scramble(g, i) for k, g in f.items()} for i, (c, f) in enumerate(units.items())}
    P = pd.read_csv(OUT / "power" / "patients.csv")
    sc = pd.read_csv(OUT / "score" / "per_cancer.csv")
    sc = sc[(sc.readout.astype(str) == "14") & (sc.covariate == "plain")].set_index(["unit", "cancer"])
    st = pd.read_csv(OUT / "score" / "tests.csv")
    st = st[(st.readout.astype(str) == "14") & (st.covariate == "plain")].set_index("unit")
    res, drop = {}, []
    for c in sorted(set(P[P.enters_cancer_cells | P.enters_fibroblast].cancer)):
        hs = host_states(A, c)
        for name, key, flag, hk in (("cancer_cells", "mal", "enters_cancer_cells", "full"), ("fibroblast", "fib", "enters_fibroblast", "loo")):
            if not P.set_index("cancer").loc[c, flag] or key not in units[c]:
                continue
            G = units[c][key]
            h = hs.get(hk)
            keep = G.donor.isin(h.index) if h is not None else pd.Series(False, index=G.index)
            drop.append(dict(unit=name, cancer=c, n=len(G), with_host=int(keep.sum()), dropped=int((~keep).sum())))
            if keep.sum() < 8:
                continue
            G = G[keep].reset_index(drop=True)
            f = h.loc[G.donor, ["x", "y"]].to_numpy(float)
            k = allc.index(c)
            res[(name, "resid", c)] = unit_arrays(Unit(G, extra=f), BASE, k, N_PERM_SCORE, logo=False, seed=[SEED, 9, k])
            res[(name, "same", c)] = unit_arrays(Unit(G), BASE, k, N_PERM_SCORE, logo=False, seed=[SEED, 10, k])
            log(f"{name} {c}: n={len(G)} C_resid={res[(name, 'resid', c)]['C']:.3f} C_same={res[(name, 'same', c)]['C']:.3f} "
                f"({(time.time() - t0) / 60:.1f} min)")
    D = pd.DataFrame(drop)
    D.to_csv(out / "dropped.csv", index=False)
    rows, per = [], []
    for name in ("cancer_cells", "fibroblast"):
        cl = sorted(c for (n_, v_, c) in res if (n_, v_) == (name, "resid"))
        if not cl:
            continue
        r = pooled_test({c: res[(name, "resid", c)] for c in cl}, cl)
        s_ = pooled_test({c: res[(name, "same", c)] for c in cl}, cl)
        rows.append(dict(unit=name, covariate="host (Re f, Im f)", **r, C_over_C_same=r["C"] / s_["C"], C_score=st.loc[name, "C"],
                         C_over_C_score=r["C"] / st.loc[name, "C"]))
        rows.append(dict(unit=name, covariate="stratum only, same patients", **s_))
        for c in cl:
            a, b = res[(name, "resid", c)], res[(name, "same", c)]
            per.append(dict(unit=name, cancer=c, n=a["n"], n_dropped=int(D[(D.unit == name) & (D.cancer == c)].dropped.iloc[0]),
                            C_resid=a["C"], p_resid=pval(a["C"], a["null"]), matched_q95=np.quantile(a["matched"], .95),
                            matched_pct=100 * np.mean(a["matched"] < a["C"]), responsive_q95=np.quantile(a["responsive"], .95),
                            responsive_pct=100 * np.mean(a["responsive"] < a["C"]), C_same=b["C"], p_same=pval(b["C"], b["null"]),
                            C_score=sc.loc[(name, c), "C"] if (name, c) in sc.index else np.nan))
    T, Pc = pd.DataFrame(rows), pd.DataFrame(per)
    Pc["C_resid_over_C_same"] = Pc.C_resid / Pc.C_same
    Pc["C_resid_over_C_score"] = Pc.C_resid / Pc.C_score
    T.to_csv(out / "tests.csv", index=False)
    Pc.to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("dropped\n" + D.to_string(index=False) + "\ntests\n" + T.round(4).to_string(index=False) + "\nper cancer\n" + Pc.round(3).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score", "resid"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--genome-jobs", type=int, default=2)
    ap.add_argument("--smoke", action="store_true", help="2 GEO + 1 Census source, 4 replicates")
    ap.add_argument("--scenario", default=None, help="power stage: run only this scenario (Dpsi1, A441 amendment)")
    ap.add_argument("--check", action="store_true", help="score code check: clock genes scrambled, 200 permutations")
    ap.add_argument("--only", nargs="*", default=None, help="restrict to these cancers (smoke test)")
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score, "resid": stage_resid}[args.stage](args)


if __name__ == "__main__":
    main()
