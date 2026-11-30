"""A447 (registered in paper/docs/registered_experiments.md, "A447"): cancer x cell-type map of timekeeping.
Within-compartment coherence C (`a441.Unit`, 14 clock genes, cohort x chemistry strata) of cancer cells, tumour fibroblasts and
the tumour endothelial, mural, myeloid, T / NK and B / plasma pseudobulks of the A441 pool (16 cancers, a cancer x compartment
cell enters with >= 10 patients of >= 50 cells), and the paired adjacent-normal design (tier P).

  power  BLIND to every real clock-gene statistic of the new compartments: counts, companion (non-clock gene) C distributions on
         the real data, and simulations whose clock genes are first permuted within stratum (+ a uniform-phase clock, `a441.simulate_counts`).
         The cache of all compartments of the pool is built here (`output/a447/cache/`; the A441 cancer-cell and fibroblast caches
         are reused, not overwritten).                                                      -> output/a447/power/
           counts.csv companions.csv power_h1.csv power_h2.csv power_h3.csv decision.csv (+ replicates_*.csv, h2_se.csv, tierP_*.csv)
  score  H447.1-3, descriptive matrix of C and coupling to the tumour-stroma host.  NOT TO BE RUN before the power note is written.
                                                                                            -> output/a447/score/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a447.py --stage power --jobs 6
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
from scipy.stats import chi2  # noqa: E402

import a401 as U  # noqa: E402
import a441 as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = U.OUT / "a447"
A441 = P.OUT
BASE, CORE, META, log, pval, pooled = U.BASE, U.CORE, U.META, U.log, P.pval, P.pooled
SEED = 447
MIN_PATIENTS, MIN_CELLS = 10, 50
N_REP, N_SET, N_PERM_SIM, N_SWAP_SIM, N_BOOT, N_PERMSET = 200, 200, 500, 1000, 200, 5
SCALES = (0.0, 0.5, 0.75)
C431 = DATA / "cache_a431"
# unit key -> compartment label of the pooled table
KEYS = {"cancer": U.MALT, "fib": "tumour:fibroblast", "endo": "tumour:endothelial", "mural": "tumour:mural",
        "myel": "tumour:myeloid", "tnk": "tumour:T_NK", "bpl": "tumour:B_plasma"}
H1 = ("endo", "mural", "myel", "tnk", "bpl")  # the five compartments of H447.1
NAME = {"cancer": "cancer_cells", "fib": "fibroblast", "endo": "endothelial", "mural": "mural", "myel": "myeloid", "tnk": "T_NK", "bpl": "B_plasma"}
ATLAS = ("GSE176078", "GSE161529")
ADJ = ("adjacent_normal:epithelial", "adjacent_normal:fibroblast")
SD_TRUE = 0.2


class Unit(P.Unit):
    """`a441.Unit` whose matching variable (`log_mean`) also holds the clock genes below the usual mean-count floor (>= 1 per
    pseudobulk), floored at the lowest retained gene: immune compartments express some clock genes at < 1 count per patient, and
    the expression-matched companions need a level for every clock gene (they then fall in the lowest bin)."""

    def log_mean(self) -> pd.Series:
        genes = [c for c in self.G.columns if c not in META]
        from common import development as dev
        lm = dev.log_mean(self.G[genes], self.depth)
        miss = [g for g in BASE.genes if g not in lm.index]
        if miss:
            x = self.G[miss].to_numpy(float)
            low = np.log((x / self.depth[:, None]).mean(0) + 1e-12)
            lm = pd.concat([lm, pd.Series(np.maximum(low, lm.min()), index=miss)])
        return lm


# ---- cache of the compartments of the pool -------------------------------------------------------------------------------------

def _wanted(G, donors, comps):
    return G[G.donor.isin(donors) & G.compartment.isin(comps) & (G.n_cells >= MIN_CELLS)].reset_index(drop=True)


def genome_a388(study, patients, mal):
    """Genome-wide pseudobulks (donor x tumour compartment, all compartments, >= 50 cells) of one A388 cohort rebuilt from counts
    (labels of `cancer_sc`, as `a402_a405.slim_a388` but every gene)."""
    import a402_a405 as A2  # noqa: F401  (sets the A246 / A387 / A149 paths of the loaders)
    import a149_lib as L
    import compute_a226 as K226
    from clocksync.genes import canonical
    limit_threads(1)
    warnings.filterwarnings("ignore")
    K226.install()
    try:
        us, _ = L.ST.units(study)
        us = [u for u in L.ST.majority_chemistry(us) if u[1] in set(patients)]
        calls = None
        if mal == L.MAL:
            calls = L.new_calls(study) if study in L.NEW else L.ST.read_calls(study)
        sums, ncell, depth, strat, sym_ = {}, {}, {}, {}, None
        for sample, patient, kind, load, chem, _ in us:
            if kind != "tumour":
                continue
            X, _g, umi, comp, barcodes, sym = load()
            lab = L.B._labels(comp, kind, sample, barcodes, calls)
            sym_ = sym if sym_ is None else sym_
            for c in set(lab):
                if c.endswith(":unassigned"):
                    continue
                i = np.flatnonzero(lab == c)
                k = (patient, c)
                sums[k] = sums.get(k, 0) + np.asarray(X[i].sum(0)).ravel()
                ncell[k] = ncell.get(k, 0) + len(i)
                depth[k] = depth.get(k, 0) + float(umi[i].sum())
                strat[k] = chem
        keys = sorted(sums)
        G = pd.DataFrame(np.vstack([sums[k] for k in keys]).astype(np.float32), columns=[canonical(str(g)) for g in sym_])
        G = G.T.groupby(level=0).sum().T
        meta = pd.DataFrame({"donor": [f"{study}|{k[0]}" for k in keys], "compartment": [k[1] for k in keys],
                             "stratum": [f"{study}|{strat[k]}" for k in keys], "n_cells": [ncell[k] for k in keys],
                             "depth": [depth[k] for k in keys]})
        return study, pd.concat([meta, G.reset_index(drop=True)], axis=1), ""
    except Exception as e:  # noqa: BLE001
        return study, None, f"{type(e).__name__}: {e}"[:300]


def source_kind(s, cen):
    if s in ATLAS:
        return "atlas"
    if (U.CACHE / f"genome_{s}.parquet").exists():
        return "a388"
    if s in U.GEO_CANCER:
        return "geo"
    if s == "bassez2021":
        return "bassez"
    if s in cen:
        return "census"
    return "unknown"


def build_cache(args, cache: Path):
    """All compartments of the donors of the A441 pool, one parquet per cancer x compartment (`<key>_<cancer>.parquet`)."""
    t0 = time.time()
    cache.mkdir(parents=True, exist_ok=True)
    parts = cache / "parts"
    parts.mkdir(exist_ok=True)
    donors = pd.read_csv(A441 / "cache" / "donors.csv")
    mal = pd.concat([pd.read_parquet(f, columns=["donor", "stratum"]) for f in sorted((A441 / "cache").glob("mal_*.parquet"))])
    stratum_of = dict(zip(mal.donor, mal.stratum))
    cen = {p.name[:-8] for p in U.CEN.glob("*.parquet")}
    srcs = sorted(donors.source.unique())
    if args.smoke:
        srcs = [s for s in ("GSE176078", "GSE281736", "GSE207493", "singlecellatlasof2_881e0e6b") if s in srcs]
        donors = donors[donors.source.isin(srcs)]
    comps = [v for k, v in KEYS.items() if k not in ("cancer", "fib")]
    kinds = {s: source_kind(s, cen) for s in srcs}
    log(f"sources: {pd.Series(kinds).value_counts().to_dict()}; unknown: {[s for s, k in kinds.items() if k == 'unknown']}")
    errs = []
    todo = [s for s in srcs if kinds[s] == "a388" and not (parts / f"{s}.parquet").exists()]
    if todo:
        mals = {}
        for s in todo:
            r = U.B.cohort_table(s, None, 1)
            mals[s] = r[2] if not isinstance(r, str) else None
        from joblib import Parallel, delayed
        res = Parallel(n_jobs=args.genome_jobs)(delayed(genome_a388)(s, [d.split("|", 1)[1] for d in donors[donors.source == s].donor], mals[s])
                                                for s in todo if mals[s])
        for s, G, e in res:
            if G is None:
                errs.append(dict(source=s, error=e))
                continue
            G = _wanted(G, set(donors.donor), comps + ["tumour:fibroblast", U.MALT])
            G.to_parquet(parts / f"{s}.parquet")
            log(f"{s}: {G.donor.nunique()} patients, {len(G)} rows ({(time.time() - t0) / 60:.1f} min)")
        from joblib.externals.loky import get_reusable_executor
        get_reusable_executor().shutdown(wait=True)
    import a426_data as R
    for s in srcs:
        if (parts / f"{s}.parquet").exists() or kinds[s] == "a388":
            continue
        try:
            if kinds[s] == "atlas":
                G = U.tidy(R.pool_rows(R.read_source(R.R1 / s / "pseudobulk.parquet")))
                G["compartment"] = G.compartment.where(G.compartment != "tumour:epithelial", U.MALT)
            elif kinds[s] == "geo":
                G, _ = U.build_geo(s, True)
            elif kinds[s] == "bassez":
                G, _ = U.build_bassez(True)
            elif kinds[s] == "census":
                G, _ = U.build_census(s, True)
            else:
                raise ValueError("no builder")
            G = _wanted(G, set(donors.donor), comps + ["tumour:fibroblast", U.MALT])
            G.to_parquet(parts / f"{s}.parquet")
            log(f"{s}: {G.donor.nunique()} patients, {len(G)} rows ({(time.time() - t0) / 60:.1f} min)")
        except Exception as e:  # noqa: BLE001
            errs.append(dict(source=s, error=f"{type(e).__name__}: {e}"[:300]))
    pd.DataFrame(errs, columns=["source", "error"]).to_csv(cache / "errors.csv", index=False)
    # assemble per compartment x cancer (inner join of the genes of the sources)
    cancer_of = dict(zip(donors.donor, donors.cancer))
    avail = [s for s in srcs if (parts / f"{s}.parquet").exists()]
    for key, comp in KEYS.items():
        if key in ("cancer", "fib"):
            continue
        fr = []
        for s in avail:
            G = pd.read_parquet(parts / f"{s}.parquet")
            G = G[G.compartment == comp]
            if len(G):
                fr.append(G)
        if not fr:
            continue
        common = [c for c in fr[0].columns if all(c in f.columns for f in fr)]
        A = pd.concat([f[common] for f in fr], ignore_index=True)
        A["stratum"] = A.donor.map(stratum_of).fillna(A.stratum)  # the stratum of the patient's cancer-cell row (one stratum per patient)
        A["cancer"] = A.donor.map(cancer_of)
        for c, g in A.groupby("cancer"):
            g.drop(columns="cancer").reset_index(drop=True).to_parquet(cache / f"{key}_{c}.parquet")
        log(f"{key}: {A.donor.nunique()} patients, {len(common) - len(META)} genes ({(time.time() - t0) / 60:.1f} min)")
        del A, fr
    # counts check of the rebuilt cancer-cell / fibroblast rows against the A441 caches (counts only)
    chk = []
    for key in ("cancer", "fib"):
        pre = "mal" if key == "cancer" else "fib"
        rb = pd.concat([pd.read_parquet(parts / f"{s}.parquet", columns=["donor", "compartment"]) for s in avail])
        rb = rb[rb.compartment == KEYS[key]]
        a441 = pd.concat([pd.read_parquet(f, columns=["donor"]) for f in (A441 / "cache").glob(f"{pre}_*.parquet")])
        a441 = a441[a441.donor.isin(set(donors.donor))]
        chk.append(dict(unit=key, rebuilt=rb.donor.nunique(), a441_cache=a441.donor.nunique(),
                        in_both=len(set(rb.donor) & set(a441.donor)), only_rebuilt=len(set(rb.donor) - set(a441.donor)),
                        only_a441=len(set(a441.donor) - set(rb.donor))))
    pd.DataFrame(chk).to_csv(cache / "check_vs_a441.csv", index=False)
    log("check vs A441 caches (patients)\n" + pd.DataFrame(chk).to_string(index=False))


def load_units(args) -> tuple[dict, pd.DataFrame]:
    """{cancer: {key: frame}} of all seven units (A441 caches for cancer cells and fibroblasts, A447 cache for the others)."""
    cache = OUT / ("cache_smoke" if args.smoke else "cache")
    if not (cache / "check_vs_a441.csv").exists():
        build_cache(args, cache)
    donors = pd.read_csv(A441 / "cache" / "donors.csv")
    if args.smoke:
        donors = donors[donors.source.isin({p.stem for p in (cache / "parts").glob("*.parquet")})]
    units = {}
    for c in sorted(donors.cancer.unique()):
        f = {}
        for key in KEYS:
            fn = (A441 / "cache" / f"{'mal' if key == 'cancer' else 'fib'}_{c}.parquet") if key in ("cancer", "fib") else cache / f"{key}_{c}.parquet"
            if fn.exists():
                G = pd.read_parquet(fn)
                G = G[G.donor.isin(set(donors.donor))] if args.smoke else G
                if len(G):
                    f[key] = G.reset_index(drop=True)
        units[c] = f
    return units, donors


# ---- tier P: adjacent normal ----------------------------------------------------------------------------------------------------

def adjacent_frames(units, donors, only_donors=None) -> dict:
    """{comp: frame} of `adjacent_normal:epithelial` / `:fibroblast` (>= 50 cells) of the A431 caches; donor `<cohort>|<id>` as the
    A441 donors; stratum = that of the patient's cancer-cell row. Only patients with cancer cells in the A441 pool are kept."""
    can = pd.concat([f["cancer"] for f in units.values() if "cancer" in f])
    st = dict(zip(can.donor, can.stratum))
    out = {c: [] for c in ADJ}
    for fn in sorted(C431.glob("*.parquet")):
        G = pd.read_parquet(fn)
        G = G[G.compartment.isin(ADJ) & G.n_cells.notna() & (G.n_cells >= MIN_CELLS)].copy()
        if G.empty:
            continue
        G["donor"] = fn.stem + "|" + G.donor.astype(str)
        G = G[G.donor.isin(st)]
        if only_donors is not None:
            G = G[G.donor.isin(only_donors)]
        if G.empty:
            continue
        G["stratum"] = G.donor.map(st)
        G = G.drop(columns=[c for c in ("cancer", "cells_raw") if c in G.columns])
        for c in ADJ:
            if (G.compartment == c).any():
                out[c].append(G[G.compartment == c])
    res = {}
    for c, fr in out.items():
        if fr:
            common = [x for x in fr[0].columns if all(x in f.columns for f in fr)]
            res[c] = pd.concat([f[common] for f in fr], ignore_index=True)
    return res


class Quad:
    """Patients with all four units (adjacent epithelium, adjacent fibroblast, cancer cells, tumour fibroblast): four `Unit`s on
    the same patients in the same order with one stratum vector, so one residualiser; DiD and its within-patient swap null."""

    def __init__(self, ep: pd.DataFrame, fa: pd.DataFrame, ca: pd.DataFrame, ft: pd.DataFrame):
        self.donors = sorted(set(ep.donor) & set(fa.donor) & set(ca.donor) & set(ft.donor))
        self.n = len(self.donors)
        fr = [f.set_index("donor").loc[self.donors].reset_index() for f in (ep, fa, ca, ft)]
        for f in fr:
            f["stratum"] = fr[2].stratum.to_numpy()
        self.units = [Unit(f) for f in fr]  # epi_adj, fib_adj, cancer, fib_tumour
        self.R = self.units[0].R
        self.cohort = np.array([d.split("|")[0] for d in self.donors])
        self.ccancer = None

    def C(self, k, counts, depth, flip=None):
        return signed_coherence(self.R @ np.log((counts + 0.5) / depth[:, None]), BASE)

    def did(self, cnt, dep, flip_e=None, flip_f=None) -> float:
        """DiD = (C_adj_epi - C_cancer) - (C_adj_fib - C_tumour_fib); `flip_*` swap the two rows of a patient within a pair."""
        ce, de, cc, dc = cnt[0], dep[0], cnt[2], dep[2]
        if flip_e is not None:
            ce, cc = np.where(flip_e[:, None], cc, ce), np.where(flip_e[:, None], ce, cc)
            de, dc = np.where(flip_e, dc, de), np.where(flip_e, de, dc)
        cf, df_, ct, dt = cnt[1], dep[1], cnt[3], dep[3]
        if flip_f is not None:
            cf, ct = np.where(flip_f[:, None], ct, cf), np.where(flip_f[:, None], cf, ct)
            df_, dt = np.where(flip_f, dt, df_), np.where(flip_f, df_, dt)
        f = lambda c, d: signed_coherence(self.R @ np.log((c + 0.5) / d[:, None]), BASE)  # noqa: E731
        return (f(ce, de) - f(cc, dc)) - (f(cf, df_) - f(ct, dt))

    def test(self, cnt, dep, n_swap, rng) -> tuple[float, float]:
        obs = self.did(cnt, dep)
        nul = np.array([self.did(cnt, dep, rng.random(self.n) < .5, rng.random(self.n) < .5) for _ in range(n_swap)])
        return obs, float((1 + np.sum(nul >= obs)) / (1 + n_swap))


# ---- companions (non-clock genes only) ------------------------------------------------------------------------------------------

def _comp_task(t):
    c, key, G, seed = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    u = Unit(G)
    return c, key, {kind: u.companions(BASE, kind, np.random.default_rng([*seed, j])) for j, kind in enumerate(("matched", "responsive"), 1)}


def run_companions(units, tasks, jobs):
    """{(cancer, key): {family: vector of C over the companion sets}}; seed [447, cancer index, key index, family]."""
    allc = sorted(units)
    keys = list(KEYS)
    T = [(c, k, units[c][k], [SEED, allc.index(c), keys.index(k)]) for c, k in tasks]
    out = {}
    with Pool(jobs) as pool:
        for i, (c, k, v) in enumerate(pool.imap_unordered(_comp_task, T, chunksize=1)):
            out[(c, k)] = v
            if (i + 1) % 20 == 0 or i + 1 == len(T):
                log(f"companions {i + 1}/{len(T)}")
    return out


# ---- H447.1 simulation --------------------------------------------------------------------------------------------------------

_S = {}


def h1_task(t):
    ki, si, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S["h1"][ki]
    scale = SCALES[si]
    Cs, nulls, rows = [], [], []
    for k, c in enumerate(S["cancers"]):
        u = S["units"][c]
        rng = np.random.default_rng([SEED, 5, ki, si, rep, k])
        y = u.adjusted(P.simulate_counts(u, "s", scale, np.nan, rng))
        C = signed_coherence(y, BASE)
        Cs.append(C)
        nulls.append(u.perm_null(y, BASE, N_PERM_SIM, np.random.default_rng([SEED, 6, ki, si, rep, k])))
    Cp, nulp = float(pooled(Cs, S["w"])), pooled(nulls, S["w"])
    p = pval(Cp, nulp)
    return dict(compartment=S["name"], scale=scale, rep=rep, C=Cp, p=p,
                above_q95=bool(Cp > S["q95"]["matched"] and Cp > S["q95"]["responsive"]))


# ---- H447.2: bootstrap SEs from permuted clock genes, simulated D_k ---------------------------------------------------------------

def _se_task(t):
    c, uc, uf, ci = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    ids = sorted(set(uc.G.donor) | set(uf.G.donor))
    ic = {d: np.flatnonzero(uc.G.donor.to_numpy() == d) for d in uc.G.donor}
    jf = {d: np.flatnonzero(uf.G.donor.to_numpy() == d) for d in uf.G.donor}
    var, ds = [], []
    for m in range(N_PERMSET):
        rng = np.random.default_rng([SEED, 21, ci, m])
        yc = uc.adjusted(P.simulate_counts(uc, "s", 0.0, np.nan, rng))
        yf = uf.adjusted(P.simulate_counts(uf, "s", 0.0, np.nan, rng))
        D = []
        for b in range(N_BOOT):
            smp = rng.choice(len(ids), len(ids))
            rc = np.concatenate([ic[ids[i]] for i in smp if ids[i] in ic])
            rf = np.concatenate([jf[ids[i]] for i in smp if ids[i] in jf])
            D.append(signed_coherence(yf[rf], BASE) - signed_coherence(yc[rc], BASE))
        var.append(np.var(D, ddof=1))
        ds.append(np.mean(D))
    return c, float(np.sqrt(np.mean(var)))


def cochran(D, se):
    """Cochran Q (inverse-variance weights), df = K - 1, p, I^2."""
    w = 1 / np.asarray(se) ** 2
    m = (w * D).sum() / w.sum()
    Q = float((w * (D - m) ** 2).sum())
    k = len(D)
    return Q, float(chi2.sf(Q, k - 1)), float(max(0.0, (Q - (k - 1)) / Q)) if Q > 0 else 0.0


def h2_power(cancers, se, comp, n_rep):
    """Simulated D_k = true_k + SE_k z, true_k ~ N(0, sd^2) (sd = 0.2, and 0 for the null); pass: p(Q) < .05 and Q above the q95 of the
    Q of the companion D_j (both families), at the real per-cancer bootstrap SEs of permuted clock genes."""
    se = np.array([se[c] for c in cancers])
    q95 = {}
    Dj = {}
    for kind in ("matched", "responsive"):
        D = np.array([comp[(c, "fib")][kind] - comp[(c, "cancer")][kind] for c in cancers]).T  # sets x cancers
        Qs = np.array([cochran(d, se)[0] for d in D])
        q95[kind] = float(np.quantile(Qs, .95))
        Dj[kind] = Qs
    rows = []
    for name, sd in (("sd0.2", SD_TRUE), ("null_sd0", 0.0)):
        for rep in range(n_rep):
            rng = np.random.default_rng([SEED, 22, int(sd * 10), rep])
            D = rng.normal(0, sd, len(cancers)) + rng.normal(0, 1, len(cancers)) * se
            Q, p, i2 = cochran(D, se)
            rows.append(dict(scenario=name, rep=rep, Q=Q, p=p, I2=i2, above_q95=bool(Q > q95["matched"] and Q > q95["responsive"]),
                             passed=bool(p < .05 and Q > q95["matched"] and Q > q95["responsive"])))
    R = pd.DataFrame(rows)
    S = R.groupby("scenario").agg(n_rep=("rep", "size"), mean_Q=("Q", "mean"), mean_I2=("I2", "mean"), p_lt_05=("p", lambda x: (x < .05).mean()),
                                  above_q95=("above_q95", "mean"), pass_rate=("passed", "mean")).reset_index()
    S["n_cancers"] = len(cancers)
    S["q95_matched"], S["q95_responsive"] = q95["matched"], q95["responsive"]
    S["median_companion_Q_matched"] = float(np.median(Dj["matched"]))
    S["median_companion_Q_responsive"] = float(np.median(Dj["responsive"]))
    S["mean_se_D"] = float(se.mean())
    return R, S


# ---- H447.3 simulation --------------------------------------------------------------------------------------------------------

def h3_task(t):
    si, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S["h3"]
    q = S["quad"]
    scen = S["scen"][si]
    cnt, dep = [], []
    for u, s in zip(q.units, scen["scales"]):
        rng = np.random.default_rng([SEED, 31, si, rep, len(cnt)])
        cnt.append(P.simulate_counts(u, "s", s, np.nan, rng))
        dep.append(u.depth)
    obs, p = q.test(cnt, dep, N_SWAP_SIM, np.random.default_rng([SEED, 32, si, rep]))
    return dict(scenario=scen["name"], rep=rep, did=obs, p=p, passed=bool(p < .05 and obs > 0))


# ---- power stage ---------------------------------------------------------------------------------------------------------------

def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_rep = 4 if args.smoke else N_REP
    units, donors = load_units(args)
    mn = 3 if args.smoke else MIN_PATIENTS
    # ---- counts (patients with a >= 50-cell pseudobulk; every row of the cache has >= 50 cells)
    rows = []
    for c, f in units.items():
        r = dict(cancer=c)
        for k in KEYS:
            r[f"n_{NAME[k]}"] = f[k].donor.nunique() if k in f else 0
        r["n_cancer_and_fibroblast"] = len(set(f["cancer"].donor) & set(f["fib"].donor)) if {"cancer", "fib"} <= set(f) else 0
        for k in KEYS:
            r[f"enters_{NAME[k]}"] = bool(r[f"n_{NAME[k]}"] >= mn)
        rows.append(r)
    N = pd.DataFrame(rows).sort_values("n_cancer_cells", ascending=False)
    N.insert(0, "tier", "map")
    # tier P
    adj = adjacent_frames(units, donors)
    can = pd.concat([f["cancer"] for f in units.values() if "cancer" in f])
    fib = pd.concat([f["fib"] for f in units.values() if "fib" in f])
    cancer_of = dict(zip(donors.donor, donors.cancer))
    ep, fa = adj.get(ADJ[0]), adj.get(ADJ[1])
    allfour = sorted(set(ep.donor) & set(fa.donor) & set(can.donor) & set(fib.donor)) if ep is not None and fa is not None else []
    prow = []
    for c in sorted({cancer_of[d] for d in set(ep.donor if ep is not None else []) | set(fa.donor if fa is not None else [])}):
        sel = lambda G: set(G.donor[G.donor.map(cancer_of) == c]) if G is not None else set()  # noqa: E731
        q = sorted(d for d in allfour if cancer_of[d] == c)
        prow.append(dict(tier="P", cancer=c, n_adjacent_epithelium=len(sel(ep)), n_adjacent_fibroblast=len(sel(fa)),
                         n_cancer_cells=len(sel(can)), n_fibroblast=len(sel(fib)), n_all_four=len(q),
                         cohorts=";".join(sorted({d.split("|")[0] for d in q}))))
    PN = pd.DataFrame(prow)
    pd.concat([N, PN], ignore_index=True).to_csv(out / "counts.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("counts\n" + N.to_string(index=False) + "\ntier P\n" + PN.to_string(index=False))
    # ---- units entering
    enter = {k: sorted(N[N[f"enters_{NAME[k]}"]].cancer) for k in KEYS}
    log({NAME[k]: len(v) for k, v in enter.items()})
    # ---- companions on the real data (non-clock genes), every entering unit
    tasks = [(c, k) for k in KEYS for c in enter[k]]
    quad = None
    if len(allfour) >= 6:
        quad = Quad(ep[ep.donor.isin(allfour)], fa[fa.donor.isin(allfour)], can[can.donor.isin(allfour)], fib[fib.donor.isin(allfour)])
        log(f"tier P: {quad.n} patients with all four units, {len(set(quad.cohort))} cohorts")
    comp = run_companions(units, tasks, args.jobs)
    crow = []
    for k in KEYS:
        cl = enter[k]
        if not cl:
            continue
        w = np.array([units[c][k].donor.nunique() for c in cl], float)
        for kind in ("matched", "responsive"):
            for c in cl:
                v = comp[(c, k)][kind]
                crow.append(dict(unit=NAME[k], cancer=c, family=kind, n=int(units[c][k].donor.nunique()), n_sets=len(v), median=np.median(v),
                                 q05=np.quantile(v, .05), q95=np.quantile(v, .95), max=v.max()))
            pv = pooled([comp[(c, k)][kind] for c in cl], w)
            crow.append(dict(unit=NAME[k], cancer="pooled", family=kind, n=int(w.sum()), n_sets=len(pv), median=np.median(pv),
                             q05=np.quantile(pv, .05), q95=np.quantile(pv, .95), max=pv.max()))
    # companion DiD of tier P (descriptive: index-paired sets of the four units, own pseudo waveforms per unit)
    qcomp = None
    if quad is not None:
        qk = {}
        for j, kind in enumerate(("matched", "responsive"), 1):
            v = [np.array(u.companions(BASE, kind, np.random.default_rng([SEED, 41, i, j]))) for i, u in enumerate(quad.units)]
            qk[kind] = (v[0] - v[2]) - (v[1] - v[3])
            crow.append(dict(unit="tierP_DiD", cancer="pooled", family=kind, n=quad.n, n_sets=len(qk[kind]), median=np.median(qk[kind]),
                             q05=np.quantile(qk[kind], .05), q95=np.quantile(qk[kind], .95), max=qk[kind].max()))
        qcomp = qk
    Cm = pd.DataFrame(crow)
    Cm.to_csv(out / "companions.csv", index=False)
    log("companions (pooled)\n" + Cm[Cm.cancer == "pooled"].round(4).to_string(index=False) + f"\n({(time.time() - t0) / 60:.1f} min)")
    # ---- H447.1
    S1, h1 = [], []
    for ki, k in enumerate(H1):
        cl = enter[k]
        if not cl:
            continue
        uu = {c: Unit(units[c][k]) for c in cl}
        pq = {f: float(Cm[(Cm.unit == NAME[k]) & (Cm.cancer == "pooled") & (Cm.family == f)].q95.iloc[0]) for f in ("matched", "responsive")}
        S1.append(dict(cancers=cl, units=uu, w=np.array([uu[c].n for c in cl], float), q95=pq, name=NAME[k]))
    _S["h1"] = S1
    t1 = [(ki, si, r) for r in range(n_rep) for si in range(len(SCALES)) for ki in range(len(S1))]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(h1_task, t1, chunksize=1)):
            res.append(r)
            if (i + 1) % 50 == 0 or i + 1 == len(t1):
                log(f"H447.1 simulations {i + 1}/{len(t1)} ({(time.time() - t0) / 60:.1f} min)")
    R1 = pd.DataFrame(res)
    R1["pass"] = (R1.p < .05) & R1.above_q95
    R1.to_csv(out / "replicates_h1.csv", index=False)
    # Holm over the five compartments within a (scale, rep) draw (independent draws per compartment)
    hp = []
    for (sc, rep), g in R1.groupby(["scale", "rep"]):
        order = g.sort_values("p")
        m = len(R1.compartment.unique())
        ok, stop = {}, False
        for i, (_, r) in enumerate(order.iterrows()):
            stop = stop or r.p >= 0.05 / (m - i)
            ok[r.compartment] = (not stop) and r.above_q95
        hp += [dict(compartment=cmp_, scale=sc, rep=rep, holm_pass=v) for cmp_, v in ok.items()]
    R1 = R1.merge(pd.DataFrame(hp), on=["compartment", "scale", "rep"])
    P1 = R1.groupby(["compartment", "scale"]).agg(n_rep=("rep", "size"), mean_C=("C", "mean"), p_lt_05=("p", lambda x: (x < .05).mean()),
                                                  above_q95=("above_q95", "mean"), pass_rate=("pass", "mean"),
                                                  pass_rate_holm=("holm_pass", "mean")).reset_index()
    ninfo = {s["name"]: (len(s["cancers"]), int(s["w"].sum())) for s in S1}
    P1["n_cancers"] = P1.compartment.map(lambda x: ninfo[x][0])
    P1["n_patients"] = P1.compartment.map(lambda x: ninfo[x][1])
    P1.to_csv(out / "power_h1.csv", index=False)
    log("power H447.1\n" + P1.round(3).to_string(index=False))
    # ---- H447.2
    both = sorted(set(enter["cancer"]) & set(enter["fib"]))
    allc = sorted(units)
    _SE = [(c, Unit(units[c]["cancer"]), Unit(units[c]["fib"]), allc.index(c)) for c in both]
    se = {}
    with Pool(args.jobs) as pool:
        for c, s in pool.imap_unordered(_se_task, _SE, chunksize=1):
            se[c] = s
    log(f"H447.2 bootstrap SEs of D (permuted clock genes): {({c: round(v, 3) for c, v in se.items()})} ({(time.time() - t0) / 60:.1f} min)")
    pd.DataFrame([dict(cancer=c, se_D_permuted_clock=se[c], n_cancer_cells=units[c]['cancer'].donor.nunique(), n_fibroblast=units[c]['fib'].donor.nunique())
                  for c in both]).to_csv(out / "h2_se.csv", index=False)
    R2, P2 = h2_power(both, se, comp, 2000 if not args.smoke else 50)
    R2.to_csv(out / "replicates_h2.csv", index=False)
    P2.to_csv(out / "power_h2.csv", index=False)
    log("power H447.2\n" + P2.round(3).to_string(index=False))
    # ---- H447.3
    P3 = pd.DataFrame()
    if quad is not None:
        _S["h3"] = dict(quad=quad, scen=[dict(name="clock s=0.75 in adj epi + adj fib + tumour fib, none in cancer cells", scales=(0.75, 0.75, 0.0, 0.75)),
                                         dict(name="equal clocks s=0.75 in all four (type I)", scales=(0.75, 0.75, 0.75, 0.75)),
                                         dict(name="no clock in any unit (type I)", scales=(0.0, 0.0, 0.0, 0.0))])
        t3 = [(si, r) for r in range(n_rep) for si in range(3)]
        res = []
        with Pool(args.jobs) as pool:
            for i, r in enumerate(pool.imap_unordered(h3_task, t3, chunksize=1)):
                res.append(r)
                if (i + 1) % 20 == 0 or i + 1 == len(t3):
                    log(f"H447.3 simulations {i + 1}/{len(t3)} ({(time.time() - t0) / 60:.1f} min)")
        R3 = pd.DataFrame(res)
        R3.to_csv(out / "replicates_h3.csv", index=False)
        P3 = R3.groupby("scenario").agg(n_rep=("rep", "size"), mean_did=("did", "mean"), p_lt_05=("p", lambda x: (x < .05).mean()),
                                        pass_rate=("passed", "mean")).reset_index()
        P3["n_patients"], P3["n_cohorts"] = quad.n, len(set(quad.cohort))
        P3.to_csv(out / "power_h3.csv", index=False)
        log("power H447.3\n" + P3.round(3).to_string(index=False))
    else:
        pd.DataFrame([dict(note=f"fewer than 6 patients with all four units ({len(allfour)}): H447.3 not simulated")]).to_csv(out / "power_h3.csv", index=False)
    # ---- decision
    dec = []
    for k in H1:
        s = P1[P1.compartment == NAME[k]].set_index("scale")
        if s.empty:
            dec.append(dict(hypothesis=f"H447.1 {NAME[k]}", pass_s0_75=np.nan, pass_s0_5=np.nan, type1=np.nan, scored=False, note="no cancer enters"))
            continue
        dec.append(dict(hypothesis=f"H447.1 {NAME[k]}", pass_s0_75=s.loc[0.75, "pass_rate"], pass_s0_5=s.loc[0.5, "pass_rate"],
                        type1=s.loc[0.0, "pass_rate"], pass_s0_75_holm=s.loc[0.75, "pass_rate_holm"], n_cancers=int(s.n_cancers.iloc[0]),
                        n_patients=int(s.n_patients.iloc[0]), scored=bool(s.loc[0.75, "pass_rate"] >= 0.8), rule="pooled pass at s=0.75 >= 0.8 (raw p<0.05 and both q95)"))
    p2 = P2.set_index("scenario")
    dec.append(dict(hypothesis="H447.2", pass_s0_75=np.nan, pass_sd0_2=p2.loc["sd0.2", "pass_rate"], type1=p2.loc["null_sd0", "pass_rate"],
                    n_cancers=int(p2.n_cancers.iloc[0]), scored=bool(p2.loc["sd0.2", "pass_rate"] >= 0.8), rule="pass at heterogeneity SD 0.2 >= 0.8"))
    if len(P3):
        p3 = P3.set_index("scenario")
        pw = p3.pass_rate.iloc[[i for i, s in enumerate(p3.index) if s.startswith("clock")][0]]
        t1_ = float(p3.pass_rate[[s for s in p3.index if "equal clocks" in s]].iloc[0])
        t0_ = float(p3.pass_rate[[s for s in p3.index if "no clock" in s]].iloc[0])
        dec.append(dict(hypothesis="H447.3", pass_s0_75=pw, type1=t1_, type1_no_clock=t0_, n_patients=quad.n, n_cohorts=len(set(quad.cohort)),
                        scored=bool(pw >= 0.8 and t1_ <= 0.07), rule="pass >= 0.8 and type I (equal clocks) <= 0.07"))
    else:
        dec.append(dict(hypothesis="H447.3", scored=False, note="too few patients with all four units"))
    D = pd.DataFrame(dec)
    D.to_csv(out / "decision.csv", index=False)
    log("decision\n" + D.round(3).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


# ---- score (written, NOT run) ---------------------------------------------------------------------------------------------------

def scramble(G: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Code check: every clock gene permuted independently across patients within stratum."""
    return P.scramble(G, seed)


def coupling_table(units, c, key, A):
    """Descriptive coupling c, |z|^2 (z2), psi of compartment `key` of cancer c to the tumour-stroma host (anchors: tumour fibroblast,
    endothelial, mural with >= 5 patients). An anchor compartment is read on its leave-one-out host (the other classes)."""
    import clocksync as cs
    Gc = A[A.cancer == c]
    classes = [a for a in U.ANCH if Gc[Gc.compartment == a].donor.nunique() >= 5]
    anchors = [a for a in classes if a != KEYS[key]]
    if len(anchors) < 2:
        return None
    cols = META + list(BASE.genes)
    tgt = units[c][key][cols].copy()
    tgt["compartment"] = KEYS[key]
    t = pd.concat([Gc[Gc.compartment.isin(anchors)][cols], tgt], ignore_index=True)
    ds = cs.Dataset(t, anchors=anchors, waveform=BASE, mixed_strata=True)
    r = ds.fit(n_boot=0, gate=False, targets=[KEYS[key]]).table.loc[KEYS[key]]
    return dict(host="loo" if KEYS[key] in U.ANCH else "full", host_classes="+".join(a.split(":")[1] for a in anchors),
                n_coupled=int(r.n), coupling=float(r.coupling), z2=float(r.z2), psi=float(r.psi), z2_debiased=float(r.z2_debiased),
                rel_amplitude=float(r.rel_amplitude), host_n=int(r.host_n))


def _coupling_task(t):
    units, c, k, A = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    try:
        return c, k, coupling_table(units, c, k, A)
    except Exception as e:  # noqa: BLE001
        return c, k, dict(error=f"{type(e).__name__}: {e}"[:200])


def stage_score(args):
    """H447.1 (scored: endothelial, T_NK; the others descriptive), H447.2 and H447.3 (descriptive), the cancer x compartment matrix.
    Writes tests.csv, matrix.csv (long), h2.csv, h3.csv (+ per-cancer D, tier-P C) to output/a447/score[_check]/."""
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_perm = 200 if args.check else P.N_PERM_SCORE
    dec = pd.read_csv(OUT / "power" / "decision.csv").set_index("hypothesis").scored.astype(bool)
    units, donors = load_units(args)
    A = P.load_anchors(args)
    if args.check:
        units = {c: {k: scramble(g, i) for k, g in f.items()} for i, (c, f) in enumerate(units.items())}
        A = scramble(A.reset_index(drop=True), 99)
    N = pd.read_csv(OUT / "power" / "counts.csv")
    N = N[N.tier == "map"]
    allc = sorted(units)
    keys = list(KEYS)
    res = {}
    for rd, wf in (("14", BASE), ("core", CORE)):
        for k in KEYS:
            for c in sorted(N[N[f"enters_{NAME[k]}"]].cancer):
                res[(rd, k, c)] = P.unit_arrays(Unit(units[c][k]), wf, allc.index(c) * 10 + keys.index(k), n_perm, logo=False,
                                                seed=[SEED, allc.index(c), keys.index(k)])
                log(f"{rd} {NAME[k]} {c} C={res[(rd, k, c)]['C']:.3f} ({(time.time() - t0) / 60:.1f} min)")
    # pooled tests (tests.csv)
    rows = []
    for rd in ("14", "core"):
        h1 = []
        for k in KEYS:
            cl = sorted(c for (r_, kk, c) in res if r_ == rd and kk == k)
            r = P.pooled_test({c: res[(rd, k, c)] for c in cl}, cl)
            lab = f"H447.1 {NAME[k]}" if k in H1 else {"fib": "H441.0 (A441 unit)", "cancer": "H441.1 (A441 unit)"}[k]
            r.update(unit=NAME[k], readout=rd, hypothesis=lab, status=("scored" if dec.get(lab, False) else "descriptive"))
            rows.append(r)
            if k in H1:
                h1.append(len(rows) - 1)
        order = sorted(h1, key=lambda i: rows[i]["p"])  # Holm over the five H447.1 compartments
        stop = False
        for j, i in enumerate(order):
            stop = stop or rows[i]["p"] >= 0.05 / (5 - j)
            rows[i]["holm_pass"] = bool((not stop) and rows[i]["clock_specific"])
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    # coupling to the tumour-stroma host (descriptive; anchors on their leave-one-out host), 14 genes
    tasks = [(units, c, k, A) for k in KEYS for c in sorted(N[N[f"enters_{NAME[k]}"]].cancer)]
    cpl = {}
    with Pool(min(args.jobs, 6)) as pool:
        for c, k, r in pool.imap_unordered(_coupling_task, tasks, chunksize=1):
            cpl[(c, k)] = r
    # matrix.csv (long): per cancer x compartment x readout
    mrows = []
    for (rd, k, c), a in res.items():
        r = dict(cancer=c, unit=NAME[k], readout=rd, n=a["n"], C=a["C"], p=pval(a["C"], a["null"]),
                 matched_q95=np.quantile(a["matched"], .95), matched_pct=100 * np.mean(a["matched"] < a["C"]),
                 responsive_q95=np.quantile(a["responsive"], .95), responsive_pct=100 * np.mean(a["responsive"] < a["C"]))
        r["clock_specific"] = bool(a["C"] > r["matched_q95"] and a["C"] > r["responsive_q95"])
        cp = cpl.get((c, k)) if rd == "14" else None
        if cp:
            r.update(cp)
        mrows.append(r)
    M = pd.DataFrame(mrows)
    M.to_csv(out / "matrix.csv", index=False)
    # H447.2 (descriptive): D_k = C_fib - C_cancer, patient-bootstrap SE (200), Q, I^2, companion Q q95
    both = sorted(set(N[N.enters_cancer_cells & N.enters_fibroblast].cancer))
    brow = []
    for c in both:
        uc, uf = Unit(units[c]["cancer"]), Unit(units[c]["fib"])
        yc, yf = uc.adjusted(uc.counts(BASE.genes)), uf.adjusted(uf.counts(BASE.genes))
        ids = sorted(set(uc.G.donor) | set(uf.G.donor))
        ic = {d: np.flatnonzero(uc.G.donor.to_numpy() == d) for d in uc.G.donor}
        jf = {d: np.flatnonzero(uf.G.donor.to_numpy() == d) for d in uf.G.donor}
        rng = np.random.default_rng([SEED, 51, allc.index(c)])
        Db = []
        for b in range(N_BOOT):
            smp = rng.choice(len(ids), len(ids))
            rc = np.concatenate([ic[ids[i]] for i in smp if ids[i] in ic])
            rf = np.concatenate([jf[ids[i]] for i in smp if ids[i] in jf])
            Db.append(signed_coherence(yf[rf], BASE) - signed_coherence(yc[rc], BASE))
        brow.append(dict(cancer=c, C_fib=res[("14", "fib", c)]["C"], C_cancer=res[("14", "cancer", c)]["C"],
                         D=res[("14", "fib", c)]["C"] - res[("14", "cancer", c)]["C"], se=float(np.std(Db, ddof=1))))
    Dt = pd.DataFrame(brow)
    Dt.to_csv(out / "h2_D_per_cancer.csv", index=False)
    Q, p2, i2 = cochran(Dt.D.to_numpy(), Dt.se.to_numpy())
    qj = {}
    for kind in ("matched", "responsive"):
        Dm = np.array([res[("14", "fib", c)][kind] - res[("14", "cancer", c)][kind] for c in both]).T
        qj[kind] = float(np.quantile([cochran(dj, Dt.se.to_numpy())[0] for dj in Dm], .95))
    pd.DataFrame([dict(hypothesis="H447.2", status="scored" if dec.get("H447.2", False) else "descriptive", n_cancers=len(both), Q=Q,
                       df=len(both) - 1, p=p2, I2=i2, q95_matched=qj["matched"], q95_responsive=qj["responsive"],
                       above_both_q95=bool(Q > qj["matched"] and Q > qj["responsive"]), mean_D=float(Dt.D.mean()),
                       sd_D=float(Dt.D.std(ddof=1)))]).to_csv(out / "h2.csv", index=False)
    # H447.3 (descriptive): patients with all four units
    adj = adjacent_frames(units, donors)
    can = pd.concat([f["cancer"] for f in units.values() if "cancer" in f])
    fib = pd.concat([f["fib"] for f in units.values() if "fib" in f])
    allfour = sorted(set(adj[ADJ[0]].donor) & set(adj[ADJ[1]].donor) & set(can.donor) & set(fib.donor))
    q = Quad(adj[ADJ[0]][adj[ADJ[0]].donor.isin(allfour)], adj[ADJ[1]][adj[ADJ[1]].donor.isin(allfour)],
             can[can.donor.isin(allfour)], fib[fib.donor.isin(allfour)])
    if args.check:
        q.units = [Unit(scramble(u.G, 50 + i)) for i, u in enumerate(q.units)]
    cnt = [u.counts(BASE.genes) for u in q.units]
    dep = [u.depth for u in q.units]
    obs, p3 = q.test(cnt, dep, 1000, np.random.default_rng([SEED, 61]))
    Cs = [signed_coherence(q.R @ np.log((cnt[i] + 0.5) / dep[i][:, None]), BASE) for i in range(4)]
    pd.DataFrame([dict(hypothesis="H447.3", status="scored" if dec.get("H447.3", False) else "descriptive", n_patients=q.n,
                       n_cohorts=len(set(q.cohort)), C_adjacent_epithelium=Cs[0], C_adjacent_fibroblast=Cs[1], C_cancer_cells=Cs[2],
                       C_tumour_fibroblast=Cs[3], epithelial_loss=Cs[0] - Cs[2], fibroblast_loss=Cs[1] - Cs[3], DiD=obs, p_swap=p3)]
                 ).to_csv(out / "h3.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("tests\n" + T.round(4).to_string(index=False) + "\nh2\n" + pd.read_csv(out / "h2.csv").round(4).T.to_string()
        + "\nh3\n" + pd.read_csv(out / "h3.csv").round(4).T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--genome-jobs", type=int, default=2)
    ap.add_argument("--smoke", action="store_true", help="4 sources, 4 replicates")
    ap.add_argument("--check", action="store_true", help="score code check: clock genes scrambled, 200 permutations")
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
