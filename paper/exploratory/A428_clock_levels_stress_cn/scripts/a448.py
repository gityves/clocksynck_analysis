"""A448 (registered in paper/docs/registered_experiments.md, "A448"; EXPLORATORY, one run): across cancer types, does bulk tumour
clock coherence follow the cancer cells' own coherence (A441 C_cancer) or the fibroblasts' (A441 C_fib)?

Bulk C (14 clock genes, `signed_coherence` of the log fractions residualised on plate / site strata and purity, the A444 design
`a444.resid`) per TCGA project on ALL primary tumours (recount3, one per patient, lowest barcode).  Purity of the main design: LUMP
(methylation, A444 cache, tumours with a 450k profile) in the 13 A444 projects, ESTIMATE (`h138_8.estimate_purity`, Yoshihara sets
without the 14 clock genes, genome-wide counts) elsewhere; sensitivity: ESTIMATE in every project on all primaries.  CPTAC-3: the
same statistic with ESTIMATE purity on the tumours of the A186 cache (cases with a paired normal), one stratum.

  E1  Spearman rho of bulk C_TCGA on C_cancer and on C_fib across types, bootstrap 90 % interval over types
  E2  C_k = a + b_c purity_k C_cancer,k + b_s (1 - purity_k) C_fib,k  (least squares, bootstrap over types)
  E3  E1 on CPTAC
  companions  200 sets per family (matched, responsive): the same pseudo gene set on both sides (bulk C per project, single-cell C
      per cancer / fibroblast unit) and rho across types; observed rho against their q95.  The sets are drawn once from a COMMON gene
      universe (mean count >= 1 in every bulk project and in every single-cell unit used, the 14 clock genes excluded by the
      sampler), matched to the clock genes on the mean log fraction averaged over projects; seeds [448, family, 0].

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A428_clock_levels_stress_cn/scripts/a448.py --jobs 6
"""
from __future__ import annotations

import argparse
import pickle
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(EXP / "A401_cancer_timekeeping" / "scripts"))
sys.path.insert(0, str(EXP / "A138_cancer_estimability" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats as sst  # noqa: E402

import a444 as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.genes import CLOCK_GENES, gene_columns  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import data as cdata  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output" / "a448"
CACHE = DATA / "cache_a448"
A441 = EXP / "A401_cancer_timekeeping" / "output" / "a441"
EST_GENES = DATA / "tcga_purity_absolute" / "estimate_pkg" / "x" / "ncomms3612-s2.xlsx"
CPTAC_CACHE = EXP / "A186_cptac_c1" / "output" / "cache"
CPTAC = {"LUAD": "LUAD", "CCRCC": "KIRC", "LSCC": "LUSC", "HNSCC": "HNSC", "PDAC": "PAAD", "STAD": "STAD"}
BASE, GENES = A.BASE, A.GENES
SEED, N_SET, N_BOOT = 448, 200, 2000
FAMILIES = ("matched", "responsive")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def sc_table() -> pd.DataFrame:
    d = pd.read_csv(A441 / "score" / "per_cancer.csv", dtype={"readout": str})
    d = d[(d.readout == "14") & (d.covariate == "plain")]
    t = d.pivot(index="cancer", columns="unit", values="C").rename(columns={"cancer_cells": "C_cancer", "fibroblast": "C_fib"})
    n = d.pivot(index="cancer", columns="unit", values="n").rename(columns={"cancer_cells": "n_cancer", "fibroblast": "n_fib"})
    return pd.concat([t, n], axis=1)


def projects(sc) -> list[str]:
    ok = {p.name for p in (DATA / "tcga" / "recount3").iterdir()}
    return [c for c in sc.index if c in ok]   # lung_mixed and other labels without a TCGA project drop out


# ---- bulk prep ------------------------------------------------------------------------------------------------------------

def estimate_sets() -> dict:
    s = pd.read_excel(EST_GENES, sheet_name="gene", header=1)
    drop = set(CLOCK_GENES)
    return {k: [g for g in s[s.Set == f"{k.capitalize()}141_UP"].Gene if g not in drop] for k in ("stromal", "immune")}


def prep_project(p):
    f = CACHE / f"{p}.pkl"
    if f.exists():
        return p, "cached"
    limit_threads(1)
    from h138_8 import estimate_purity
    t0 = time.time()
    b = cdata._builder("tcga_paired")
    s = b.samples_of(p)
    t = s[s.sample_type == "Primary Tumor"].sort_values("barcode").drop_duplicates("patient").reset_index(drop=True)
    ct = b.counts_of(p, t)
    clock = b.T.clock_columns(ct.columns)
    ct = ct.rename(columns=dict(zip(clock, GENES)))        # CIART carries its recount3 alias until here
    depth = ct.sum(axis=1).to_numpy(float)
    est = estimate_purity(ct, estimate_sets())
    keep = [g for g in ct.columns[(ct.mean(axis=0) >= 1).to_numpy()]] + [g for g in GENES if g not in ct.columns[(ct.mean(axis=0) >= 1).to_numpy()]]
    obs = pd.DataFrame(dict(barcode=t.barcode.to_numpy(), depth=depth, estimate=est.purity.to_numpy(float)))
    lump = {}
    mf = A.CACHE / f"{p}.pkl"
    if mf.exists():
        lump = pd.read_pickle(mf)["obs"].set_index("barcode").lump.to_dict()
    obs["lump"] = obs.barcode.map(lump).astype(float)
    lm = np.log((ct[keep].to_numpy(float) / depth[:, None]).mean(0) + 1e-12)
    with open(f, "wb") as h:
        pickle.dump(dict(obs=obs, genes=keep, lm=pd.Series(lm, index=keep), counts=ct[keep].to_numpy(np.float32)), h)
    return p, f"{len(obs)} primaries, {obs.lump.notna().sum()} with LUMP, {len(keep)} genes, {time.time() - t0:.0f}s"


class Bulk:
    """Primary tumours of one project: counts of the stored genes, depth, strata and the two purities."""

    def __init__(self, p, z=None):
        z = z or pickle.load(open(CACHE / f"{p}.pkl", "rb"))
        self.p, self.o, self.genes, self.lm = p, z["obs"], z["genes"], z["lm"]
        self.cnt = pd.DataFrame(z["counts"], columns=self.genes)

    def design(self, purity: str):
        """(rows, strata codes, purity, depth) of the main design (LUMP where the project has it) or of ESTIMATE on all primaries."""
        o = self.o
        use_lump = purity == "main" and o.lump.notna().any()
        rows = np.flatnonzero(o.lump.notna()) if use_lump else np.arange(len(o))
        pur = o.lump.to_numpy(float) if use_lump else o.estimate.to_numpy(float)
        ok = rows[np.isfinite(pur[rows])]
        codes = pd.factorize(A.strata_of(o.barcode.to_numpy()[ok]))[0]
        return ok, codes, pur[ok], o.depth.to_numpy(float)[ok], ("LUMP" if use_lump else "ESTIMATE")

    def C(self, wf, purity: str) -> float:
        rows, codes, pur, depth = self.design(purity)[:4]
        y = np.log((self.cnt[list(wf.genes)].to_numpy(float)[rows] + 0.5) / depth[:, None])
        return float(signed_coherence(A.resid(y, codes, pur), wf))


def bulk_tcga(args, ps):
    rows = []
    for p in ps:
        B = Bulk(p)
        r = dict(project=p, n_primaries=len(B.o))
        for tag, pur in (("main", "main"), ("estimate", "estimate")):
            rr, codes, pv, _, name = B.design(pur)
            r.update({f"n_{tag}": len(rr), f"C_{tag}": B.C(BASE, pur), f"purity_{tag}": float(pv.mean()), f"purity_type_{tag}": name,
                      f"n_strata_{tag}": int(codes.max() + 1)})
        r["mean_estimate_all"] = float(B.o.estimate.mean())
        rows.append(r)
        log("bulk", p, f"C_main {r['C_main']:.3f} ({r['purity_type_main']}, n={r['n_main']}) C_estimate {r['C_estimate']:.3f}")
    return pd.DataFrame(rows)


def bulk_cptac():
    from h138_8 import estimate_purity
    rows = []
    sets = estimate_sets()
    for tp, proj in CPTAC.items():
        z = np.load(CPTAC_CACHE / f"{tp}.npz", allow_pickle=False)
        ct = pd.DataFrame(z["ct"].astype(np.float64), columns=[str(g) for g in z["genes"]])
        idx = gene_columns(list(ct.columns), GENES)
        assert (idx >= 0).all()
        clock = ct.to_numpy()[:, idx]
        depth = ct.sum(axis=1).to_numpy(float)
        pur = estimate_purity(ct, sets).purity.to_numpy(float)
        y = np.log((clock + 0.5) / depth[:, None])
        ok = np.isfinite(pur)
        C = float(signed_coherence(A.resid(y[ok], np.zeros(ok.sum(), int), pur[ok]), BASE))
        rows.append(dict(type=tp, project=proj, n=int(ok.sum()), C=C, purity=float(pur[ok].mean()), purity_type="ESTIMATE", n_strata=1))
        log("cptac", tp, f"n={ok.sum()} C={C:.3f} purity={pur[ok].mean():.3f}")
    return pd.DataFrame(rows)


# ---- estimates ------------------------------------------------------------------------------------------------------------

def rho(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan
    return float(sst.spearmanr(x, y).statistic)


def boot_rho(x, y, n_boot, seed):
    rng = np.random.default_rng(seed)
    n = len(x)
    v = np.array([rho(np.asarray(x)[i], np.asarray(y)[i]) for i in (rng.integers(0, n, n) for _ in range(n_boot))])
    v = v[np.isfinite(v)]
    return float(np.quantile(v, .05)), float(np.quantile(v, .95)), len(v)


def mixing(df, bulk_col, pur_col, n_boot, seed):
    """Least squares of the bulk C on [1, purity C_cancer, (1 - purity) C_fib] over types with both single-cell readouts."""
    d = df.dropna(subset=[bulk_col, pur_col, "C_cancer", "C_fib"])

    def fit(d):
        X = np.column_stack([np.ones(len(d)), d[pur_col] * d.C_cancer, (1 - d[pur_col]) * d.C_fib])
        coef = np.linalg.lstsq(X, d[bulk_col].to_numpy(float), rcond=None)[0]
        return coef, X

    coef, X = fit(d)
    y = d[bulk_col].to_numpy(float)
    res = y - X @ coef
    r2 = 1 - res.var() / y.var()
    rng = np.random.default_rng(seed)
    bs = np.array([fit(d.iloc[i])[0] for i in (rng.integers(0, len(d), len(d)) for _ in range(n_boot))])
    return dict(n=len(d), a=coef[0], b_cancer=coef[1], b_stroma=coef[2], R2=float(r2),
                **{f"{k}_{s}": float(np.quantile(bs[:, j], q)) for j, k in enumerate(("a", "b_cancer", "b_stroma")) for s, q in (("lo", .05), ("hi", .95))},
                p_b_cancer_gt0_boot=float(np.mean(bs[:, 1] > 0)))


def estimates(M, Mc, n_boot):
    rows = []
    for bcol, tag in (("C_main", "TCGA main"), ("C_estimate", "TCGA ESTIMATE-all")):
        for sc in ("C_cancer", "C_fib"):
            d = M.dropna(subset=[bcol, sc])
            lo, hi, nb = boot_rho(d[bcol], d[sc], n_boot, [SEED, 1, ["C_main", "C_estimate"].index(bcol), ["C_cancer", "C_fib"].index(sc)])
            rows.append(dict(estimate="E1", bulk=tag, single_cell=sc, n_types=len(d), rho=rho(d[bcol], d[sc]), lo90=lo, hi90=hi, n_boot_valid=nb))
        d = M.dropna(subset=[bcol, "C_cancer", "C_fib"])        # difference of the two rho on types with both readouts
        rng = np.random.default_rng([SEED, 2])
        diffs = []
        for i in (rng.integers(0, len(d), len(d)) for _ in range(n_boot)):
            a, b = rho(d[bcol].iloc[i], d.C_cancer.iloc[i]), rho(d[bcol].iloc[i], d.C_fib.iloc[i])
            if np.isfinite(a) and np.isfinite(b):
                diffs.append(a - b)
        rows.append(dict(estimate="E1 diff", bulk=tag, single_cell="rho_cancer - rho_fib", n_types=len(d),
                         rho=rho(d[bcol], d.C_cancer) - rho(d[bcol], d.C_fib), lo90=float(np.quantile(diffs, .05)), hi90=float(np.quantile(diffs, .95)),
                         n_boot_valid=len(diffs)))
    for bcol, pcol, tag in (("C_main", "purity_main", "TCGA main (LUMP / ESTIMATE)"), ("C_estimate", "purity_estimate", "TCGA ESTIMATE-all"),):
        rows.append(dict(estimate="E2", bulk=tag, **mixing(M, bcol, pcol, n_boot, [SEED, 3])))
    for sc in ("C_cancer", "C_fib"):
        d = Mc.dropna(subset=["C", sc])
        lo, hi, nb = boot_rho(d.C, d[sc], n_boot, [SEED, 4, len(sc)])
        rows.append(dict(estimate="E3", bulk="CPTAC", single_cell=sc, n_types=len(d), rho=rho(d.C, d[sc]), lo90=lo, hi90=hi, n_boot_valid=nb))
    return pd.DataFrame(rows)


# ---- companions -----------------------------------------------------------------------------------------------------------

_G = {}


def comp_task(t):
    kind, j = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    w = _G["sets"][kind][j]
    bulk = {pur: np.array([B.C(w, pur) for B in _G["bulk"]]) for pur in ("main", "estimate")}
    sc = {u: np.array([signed_coherence(U.adjusted(U.counts(w.genes)), w) for U in _G[u]]) for u in ("mal", "fib")}
    r = dict(family=kind, set=j)
    for pur, bv in bulk.items():
        for u, name in (("mal", "C_cancer"), ("fib", "C_fib")):
            m = _G[f"{u}_idx"]
            r[f"rho_{pur}_{name}"] = rho(bv[m], sc[u])
    return r


def universe_and_sets(ps, bulks, units, n_set):
    """Gene universe (mean count >= 1 in every bulk project and every single-cell unit) and the shared pseudo sets."""
    genes = set(bulks[0].genes)
    for B in bulks[1:]:
        genes &= set(B.genes)
    for U in units:
        mean = U.G.drop(columns=["donor", "compartment", "stratum", "depth"], errors="ignore").mean()
        genes &= set(mean.index[mean >= 1])
    genes |= set(GENES)
    lm = pd.concat([B.lm.reindex(sorted(genes)) for B in bulks], axis=1).mean(axis=1).dropna()
    log(f"companion universe: {len(lm)} genes ({len(set(GENES) & set(lm.index))}/14 clock genes in it)")
    sets = {k: pseudo_waveforms(lm, n_set, np.random.default_rng([SEED, j, 0]), BASE, k) for j, k in enumerate(FAMILIES, 1)}
    return sets, len(lm)


def companions(ps, bulks, n_set, jobs, obs_rho):
    import a441 as Q
    sc = sc_table()
    units, idx = {}, {}
    for u, key, col in (("mal", "mal", "C_cancer"), ("fib", "fib", "C_fib")):
        ok = [i for i, p in enumerate(ps) if np.isfinite(sc.loc[p, col]) if (A441 / "cache" / f"{key}_{p}.parquet").exists()]
        idx[u] = np.array(ok)
        units[u] = [Q.Unit(pd.read_parquet(A441 / "cache" / f"{key}_{ps[i]}.parquet")) for i in ok]
        for i, U in zip(ok, units[u]):   # reproduce A441 C of the unit
            c = float(signed_coherence(U.adjusted(U.counts(BASE.genes)), BASE))
            assert abs(c - sc.loc[ps[i], col]) < 1e-6, (ps[i], u, c, sc.loc[ps[i], col])
    sets, nu = universe_and_sets(ps, [bulks[i] for i in range(len(ps))], units["mal"] + units["fib"], n_set)
    _G.update(sets=sets, bulk=bulks, mal=units["mal"], fib=units["fib"], mal_idx=idx["mal"], fib_idx=idx["fib"])
    tasks = [(k, j) for k in FAMILIES for j in range(n_set)]
    t0, res = time.time(), []
    with Pool(jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(comp_task, tasks, chunksize=4)):
            res.append(r)
            if (i + 1) % 50 == 0 or i + 1 == len(tasks):
                log(f"companions {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(res).sort_values(["family", "set"]).reset_index(drop=True)
    R["universe_genes"] = nu
    return R


def companion_summary(R, E):
    rows = []
    for fam in FAMILIES + ("both",):
        sub = R if fam == "both" else R[R.family == fam]
        for pur, tag in (("main", "TCGA main"), ("estimate", "TCGA ESTIMATE-all")):
            for sc in ("C_cancer", "C_fib"):
                v = sub[f"rho_{pur}_{sc}"].dropna().to_numpy()
                o = float(E[(E.estimate == "E1") & (E.bulk == tag) & (E.single_cell == sc)].rho.iloc[0])
                rows.append(dict(family=fam, bulk=tag, single_cell=sc, n_sets=len(v), observed_rho=o, null_median=float(np.median(v)),
                                 null_q95=float(np.quantile(v, .95)), pct_below_observed=float(100 * np.mean(v < o)), p_one_sided=float((1 + np.sum(v >= o)) / (1 + len(v)))))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true", help="4 projects, 10 sets, 100 bootstrap resamples")
    args = ap.parse_args()
    limit_threads(1)
    out = OUT / ("smoke" if args.smoke else "")
    out.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    sc = sc_table()
    ps = projects(sc)
    if args.smoke:
        ps = [p for p in ps if p in ("BRCA", "LUAD", "COAD", "ESCA", "PAAD", "OV")]
    log("projects", ps)
    with Pool(min(args.jobs, 4)) as pool:                       # genome-wide count matrices: at most 4 at a time
        for p, msg in pool.imap_unordered(prep_project, ps):
            log("prep", p, msg)
    TC = bulk_tcga(args, ps)
    CP = bulk_cptac()
    TC.to_csv(out / "bulk_tcga.csv", index=False)
    CP.to_csv(out / "bulk_cptac.csv", index=False)
    M = TC.merge(sc, left_on="project", right_index=True, how="left")
    M["has_fib"] = M.C_fib.notna()
    M.to_csv(out / "merged.csv", index=False)
    Mc = CP.merge(sc, left_on="project", right_index=True, how="left")
    Mc.to_csv(out / "merged_cptac.csv", index=False)
    n_boot = 100 if args.smoke else N_BOOT
    E = estimates(M, Mc, n_boot)
    E.to_csv(out / "estimates.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("merged\n" + M.round(3).to_string(index=False))
    log("estimates\n" + E.round(3).to_string(index=False))
    bulks = [Bulk(p) for p in ps]
    R = companions(ps, bulks, 10 if args.smoke else N_SET, args.jobs, None)
    R.to_csv(out / "companions_sets.csv", index=False)
    S = companion_summary(R, E)
    S.to_csv(out / "companions.csv", index=False)
    log("companions\n" + S.round(3).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
