"""A431: are PER1 / RORA lower in the cancer cells themselves? (single-cell pseudobulks, paired within patient)
(registered in paper/docs/registered_experiments.md, A431; one scoring run.)

Designs (pseudobulks = genome-wide counts of one compartment of one patient; log2(CPM + 1) on the compartment's own library):
  D1  called-malignant vs called-normal tumour epithelium of the SAME tumour sample (A423 split cache; reference = normal epithelium)
  D2  tumour-sample malignant (copy-number called, A149 / A388 label) vs adjacent-normal epithelium (reference = adjacent normal)
  D3f / D3e  tumour vs adjacent-normal fibroblasts / endothelium of the same patient (reference = adjacent normal)
Per cohort and gene g over patients i:   Delta_ig = a_g + b_IEG dIEG_i + beta y_hat_ig + e   (A430 model: leave-gene-out y_hat of the
reference compartment, GTEx waveform; centred on the cohort's reference-compartment mean), pooled over cohorts (>= 4 patients) by
REML + HKSJ (a427); the same model on 200 expression-decile-matched gene sets per cohort (companions).

    python -I a431.py --stage build [--jobs 3]        genome-wide pseudobulks of the D2 / D3 cohorts (cache in $SCCC_DATA/cache_a431)
    python -I a431.py --stage score [--smoke] [--out DIR]
--smoke: the target / reference labels are swapped at random within each patient (seed 1); writes to --out only, prints nothing
about estimates."""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--stage", choices=["build", "score"], required=True)
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--jobs", type=int, default=3)
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a431")
args = ap.parse_args()
args.jobs = min(args.jobs, 4)
OUT = args.out
if args.smoke:
    assert OUT != HERE.parent / "output" / "a431", "--smoke needs --out DIR"
OUT.mkdir(parents=True, exist_ok=True)

PAPER = HERE.parents[2]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
for p in ("A227_tme_compartment_pairing", "A149_paired_tumour_normal", "A151_fibroblast_pairing", "A226_stroma_pairing_confirm"):
    sys.path.insert(0, str(EXP / p / "scripts"))
sys.path.insert(0, str(HERE))
sys.argv = ["a430"]                      # a430 / a428 parse sys.argv at import (their defaults write nothing new)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a430 as B  # noqa: E402
import a428 as A  # noqa: E402
import a149_lib as L  # noqa: E402
import compute_a227 as M  # noqa: E402
from a427 import holm  # noqa: E402
from clocksync import deviation  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

DATA = A.DATA
CACHE = DATA / "cache_a431"
A423C = EXP / "A401_cancer_timekeeping" / "output" / "a423" / "cache"
GENES, IEG, WF, LN2 = A.GENES, A.IEG, B.WF, B.LN2
PRIMARY = ["PER1", "RORA"]
CALLN, CALLM = "tumour:epi_called_normal", "tumour:epi_called_malignant"
MALC, NORM = "tumour:malignant", "adjacent_normal:epithelial"
D23 = {"D2": (MALC, NORM), "D3f": ("tumour:fibroblast", "adjacent_normal:fibroblast"),
       "D3e": ("tumour:endothelial", "adjacent_normal:endothelial")}
MIN_PAT, N_SETS = 4, 200
say = A.say


# ---- build: genome-wide pseudobulks of the D2 / D3 cohorts --------------------------------------------------------------------------
def build_one(study):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f = CACHE / f"{study}.parquet"
    if f.exists():
        return study, "cached"
    try:
        M.K.install()
        pb = M.table(study)
        comps = {c for pr in D23.values() for c in pr}
        sub = pb[pb.compartment.isin(comps)]
        has = lambda a, b: sorted(set(sub[sub.compartment == a].donor) & set(sub[sub.compartment == b].donor))
        pts = {d: has(*pr) for d, pr in D23.items()}
        pts = {d: p for d, p in pts.items() if len(p) >= MIN_PAT}
        if not pts:
            return study, "no design"
        allp = sorted({x for p in pts.values() for x in p})
        want = {c for d in pts for c in D23[d]}
        calls = None
        if MALC in want:
            calls = L.new_calls(study) if study in L.NEW else L.ST.read_calls(study)
        us, _ = L.ST.units(study)
        us = [u for u in L.ST.majority_chemistry(us) if u[1] in set(allp)]
        sums, depth, genes = {}, {}, None
        for sample, patient, kind, load, chem, _ in us:
            X, _g, umi, comp, barcodes, sym = load()
            lab = L.B._labels(comp, kind, sample, barcodes, calls)
            genes = pd.Index(sym) if genes is None else genes
            for c in want:
                i = np.flatnonzero(lab == c)
                if len(i):
                    k = (patient, c)
                    sums[k] = sums.get(k, 0) + np.asarray(X[i].sum(0)).ravel()
                    depth[k] = depth.get(k, 0) + float(umi[i].sum())
        keys = sorted(sums)
        G = pd.DataFrame(np.vstack([sums[k] for k in keys]).astype(np.float32), columns=genes)
        G.columns = [canonical(str(g)) for g in G.columns]
        G = G.T.groupby(level=0).sum().T
        meta = pd.DataFrame({"donor": [k[0] for k in keys], "compartment": [k[1] for k in keys], "depth": [depth[k] for k in keys]})
        G = pd.concat([meta, G.reset_index(drop=True)], axis=1)
        n = sub.drop_duplicates(["donor", "compartment"]).set_index(["donor", "compartment"]).n_cells
        G["n_cells"] = [n.get((d, c), np.nan) for d, c in zip(G.donor, G.compartment)]
        G["cancer"] = M.cancer(study)
        CACHE.mkdir(parents=True, exist_ok=True)
        G.to_parquet(f)
        return study, f"ok {G.shape}"
    except Exception as e:  # noqa: BLE001
        return study, f"ERROR {type(e).__name__}: {e}"[:300]


def stage_build():
    CACHE.mkdir(parents=True, exist_ok=True)
    cohorts = M.cohort_list()
    res = Parallel(n_jobs=args.jobs)(delayed(build_one)(s) for s in cohorts)
    for s, r in res:
        say(s, r)
    pd.DataFrame(res, columns=["study", "status"]).to_csv(CACHE / "build_status.csv", index=False)


# ---- data layer: cohorts of each design ----------------------------------------------------------------------------------------------
META = ["donor", "compartment", "depth", "n_cells", "median_umi", "cancer", "stratum", "source"]


def cohorts_d1():
    out = []
    for f in sorted(A423C.glob("split_*_patients.csv")):
        s = f.name[len("split_"):-len("_patients.csv")]
        pq = A423C / f"split_{s}.parquet"
        if not pq.exists():
            continue
        G = pd.read_parquet(pq)
        G = G[G.compartment.isin([CALLN, CALLM])]
        if G.empty:
            continue
        t = pd.read_csv(f)
        canc = t.set_index("donor").cancer
        pt = sorted(set(G[G.compartment == CALLN].donor) & set(G[G.compartment == CALLM].donor))
        pt = [d for d in pt if isinstance(canc.get(d), str)]
        if len(pt) < MIN_PAT:
            continue
        out.append(dict(design="D1", cohort=s, cancer=canc[pt[0]], pts=pt, G=G, tgt=CALLM, ref=CALLN,
                        cancer_of={d: canc[d] for d in pt}))
    return out


def cohorts_d23():
    out = []
    for f in sorted(CACHE.glob("*.parquet")):
        G = pd.read_parquet(f)
        G = G[G.n_cells.notna()].reset_index(drop=True)      # rows of the A149 / A227 table only (>= 50 cells, median UMI >= 1,500)
        s = f.stem
        for d, (a, b) in D23.items():
            pt = sorted(set(G[G.compartment == a].donor) & set(G[G.compartment == b].donor))
            if len(pt) >= MIN_PAT:
                out.append(dict(design=d, cohort=s, cancer=G.cancer.iloc[0], pts=pt, G=G, tgt=a, ref=b,
                                cancer_of={x: G.cancer.iloc[0] for x in pt}))
    return out


def gene_cols(G):
    return [c for c in G.columns if c not in META and c not in ("cancer",)]


def log2cpm(G, rows_idx, gcols):
    X = G.loc[rows_idx, gcols].to_numpy(np.float64)
    lib = X.sum(1, keepdims=True)
    return np.log2(X / lib * 1e6 + 1.0), lib.ravel()


def prepare(co, rng_swap):
    """Aligned log2 CPM of target and reference (patients x genes) plus per-compartment cell / UMI summaries."""
    G = co["G"]
    pts = co["pts"]
    gc = gene_cols(G)
    gc = [g for g in gc if G[g].notna().all()]
    ixt = {d: i for i, d in zip(G.index[G.compartment == co["tgt"]], G.donor[G.compartment == co["tgt"]])}
    ixr = {d: i for i, d in zip(G.index[G.compartment == co["ref"]], G.donor[G.compartment == co["ref"]])}
    it, ir = [ixt[d] for d in pts], [ixr[d] for d in pts]
    if rng_swap is not None:                      # smoke: swap target / reference at random within patient
        sw = rng_swap.random(len(pts)) < 0.5
        it, ir = [r if s else t for t, r, s in zip(it, ir, sw)], [t if s else r for t, r, s in zip(it, ir, sw)]
    T, _ = log2cpm(G, it, gc)
    R, _ = log2cpm(G, ir, gc)
    summ = {}
    for nm, ix in (("T", it), ("R", ir)):
        summ[f"cells_{nm}"] = G.loc[ix, "n_cells"].to_numpy(float)
        if "median_umi" in G and G.loc[ix, "median_umi"].notna().all():
            summ[f"umi_{nm}"] = G.loc[ix, "median_umi"].to_numpy(float)
        else:
            summ[f"umi_{nm}"] = (G.loc[ix, "depth"] / G.loc[ix, "n_cells"]).to_numpy(float)
    return dict(genes=pd.Index(gc), T=T, R=R, **summ)


# ---- model ------------------------------------------------------------------------------------------------------------------------
def ols(Y, X):
    """OLS of columns of Y on X; returns coefficient rows and SEs (k x m); None if df < 1."""
    n, k = X.shape
    if n - k < 1 or not (np.isfinite(X).all() and np.isfinite(Y).all()):
        return None
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ Y
    r = Y - X @ b
    s2 = (r * r).sum(0) / (n - k)
    se = np.sqrt(np.outer(np.diag(XtXi), s2))
    return b, se


def ieg_score(P):
    """A221 definition: mean over the 10 IEG genes of the within-cohort z of log2 CPM over target + reference rows."""
    both = np.vstack([P["T"], P["R"]])
    ix = [P["genes"].get_loc(g) for g in IEG if g in P["genes"]]
    ix = [i for i in ix if both[:, i].std() > 0]              # genes with no variance in the cohort carry no score
    z = (both[:, ix] - both[:, ix].mean(0)) / both[:, ix].std(0)
    s = z.mean(1)
    n = len(P["T"])
    return s[:n] - s[n:], len(ix)


def decile_pools(P, clock, rng_edges=None):
    """Candidate genes of each expression decile of the reference compartment (mean log2 CPM over patients; non-clock, non-IEG,
    expressed in the reference)."""
    m = P["R"].mean(0)
    bad = {P["genes"].get_loc(g) for g in list(GENES) + IEG if g in P["genes"]}
    cand = np.array([i for i in np.flatnonzero(m > 0) if i not in bad])
    edges = np.quantile(m[cand], np.linspace(0, 1, 11)[1:-1])
    dec = np.digitize(m[cand], edges)
    return cand, dec, edges, m


def score_cohort(co, rng_swap, rng_comp, nsets):
    P = prepare(co, rng_swap)
    n = len(co["pts"])
    gi = {g: P["genes"].get_loc(g) for g in GENES if g in P["genes"]}
    dieg, nieg = ieg_score(P)
    delta = P["T"] - P["R"]
    ref = P["R"].mean(0)
    cand, dec, edges, mref = decile_pools(P, gi)
    rows, rel, comp = [], [], {}
    for g in GENES:
        if g not in gi:
            continue
        wf13, wfg = WF.drop(g), WF.subset([g])
        c13 = [P["genes"].get_loc(h) for h in wf13.genes if h in P["genes"]]
        if len(c13) < 13:
            continue
        Y = P["R"][:, c13] - ref[c13]
        yh = B.yhat_gene(Y, wf13, wfg)
        rs = []
        for A_, B_ in deviation.split_genes(wf13, B.N_SPLIT, rng_comp):
            ca = [P["genes"].get_loc(h) for h in A_]
            cb = [P["genes"].get_loc(h) for h in B_]
            ya = B.yhat_gene(P["R"][:, ca] - ref[ca], WF.subset(A_), wfg)
            yb = B.yhat_gene(P["R"][:, cb] - ref[cb], WF.subset(B_), wfg)
            rs.append(np.corrcoef(ya, yb)[0, 1])
        rs = np.array(rs)
        y = delta[:, gi[g]]
        X1 = np.column_stack([np.ones(n), dieg])
        X2 = np.column_stack([np.ones(n), yh, dieg])
        f1, f2 = ols(y[:, None], X1), ols(y[:, None], X2)
        row = dict(design=co["design"], cohort=co["cohort"], cancer=co["cancer"], gene=g, n=n,
                   delta_unadj=y.mean(), se_delta_unadj=y.std(ddof=1) / np.sqrt(n),
                   mean_yhat=yh.mean(), sd_yhat=yh.std(ddof=1), mean_dIEG=dieg.mean())
        if f1 is not None:
            row.update(a_ieg=f1[0][0, 0], se_a_ieg=f1[1][0, 0], b_ieg_only=f1[0][1, 0])
        if f2 is not None:
            row.update(a=f2[0][0, 0], se_a=f2[1][0, 0], beta=f2[0][1, 0], se_beta=f2[1][1, 0], b_ieg=f2[0][2, 0], se_b_ieg=f2[1][2, 0])
        rows.append(row)
        rel.append(dict(design=co["design"], cohort=co["cohort"], gene=g, n=n, r_half=B.fisher_pool(rs, np.full(len(rs), n))))
        # companions: nsets decile-matched genes; same design matrix (y_hat of the clock gene g)
        d = np.digitize(mref[gi[g]], edges)
        pool = cand[dec == d]
        pool = pool[pool != gi[g]]
        pick = rng_comp.choice(pool, nsets, replace=True)
        Yc = delta[:, pick]
        fc = ols(Yc, X2)
        if fc is not None:
            comp[g] = (fc[0][0], fc[1][0])
    return rows, rel, comp, P, nieg


def pool_est(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float)
    m = np.isfinite(est) & np.isfinite(se) & (se > 0)
    if m.sum() < 2:
        return None
    return A.random_effects(est[m], se[m]) if hasattr(A, "random_effects") else None


def stage_score():
    smoke = args.smoke
    nsets = 10 if smoke else N_SETS
    rng_swap = np.random.default_rng(1) if smoke else None
    rng_comp = np.random.default_rng([431, 0])
    cohorts = cohorts_d1() + cohorts_d23()
    say("cohorts", len(cohorts))
    R_, REL, COMP, CNT = [], [], {}, []
    for co in cohorts:
        rows, rel, comp, P, nieg = score_cohort(co, rng_swap, rng_comp, nsets)
        R_ += rows
        REL += rel
        for g, v in comp.items():
            COMP[(co["design"], co["cohort"], g)] = v
        n = len(co["pts"])
        CNT.append(dict(level="cohort", design=co["design"], cancer=co["cancer"], cohort=co["cohort"], cohorts=1, patients=n,
                        median_cells_target=np.median(P["cells_T"]), median_cells_reference=np.median(P["cells_R"]),
                        median_umi_target=np.median(P["umi_T"]), median_umi_reference=np.median(P["umi_R"]), n_ieg_genes=nieg))
        say(co["design"], co["cohort"], "n", n)
    pg = pd.DataFrame(R_)
    pg.to_csv(OUT / "per_gene_cohort.csv", index=False)
    rel = pd.DataFrame(REL)
    cnt = pd.DataFrame(CNT)
    # aggregated counts: per design x cancer and per design (medians over patients' cohorts' medians, weighted by nothing)
    agg = []
    for (d, c), x in cnt.groupby(["design", "cancer"]):
        agg.append(dict(level="design_cancer", design=d, cancer=c, cohorts=len(x), patients=x.patients.sum(),
                        **{k: np.average(x[k], weights=x.patients) for k in x if k.startswith("median_")}))
    for d, x in cnt.groupby("design"):
        agg.append(dict(level="design", design=d, cancer="all", cohorts=len(x), patients=x.patients.sum(),
                        **{k: np.average(x[k], weights=x.patients) for k in x if k.startswith("median_")}))
    pd.concat([pd.DataFrame(agg), cnt], ignore_index=True).to_csv(OUT / "counts.csv", index=False)

    a428 = pd.read_csv(HERE.parent / "output" / "pooled.csv").set_index("gene")
    out, comp_rows = [], []
    for d in pg.design.unique():
        for g in GENES:
            x = pg[(pg.design == d) & (pg.gene == g)].dropna(subset=["a"])
            if len(x) < 2:
                continue
            ra, rb, rbi = A.pool(x.a, x.se_a), A.pool(x.beta, x.se_beta), A.pool(x.b_ieg, x.se_b_ieg)
            rai = A.pool(x.a_ieg, x.se_a_ieg)
            ru = A.pool(x.delta_unadj, x.se_delta_unadj)
            rr = rel[(rel.design == d) & (rel.gene == g)]
            r = B.fisher_pool(rr.r_half.to_numpy(), np.maximum(rr.n.to_numpy() - 3.0, 1.0))
            R = B.sb(r)
            my = x.mean_yhat.mean()
            bc = rb["pooled"] / R
            ac = rai["pooled"] - bc * my
            tq = float(__import__("scipy.stats", fromlist=["t"]).t.ppf(0.975, ra["k"] - 1))
            ac_lo, ac_hi = ac - tq * ra["se_hksj"], ac + tq * ra["se_hksj"]
            st = __import__("scipy.stats", fromlist=["t"])
            ac_p = float(st.t.cdf(ac / ra["se_hksj"], ra["k"] - 1))
            # companions pooled per set over the same cohorts
            cs_ = []
            for k in range(nsets):
                est, se = [], []
                for co in x.cohort:
                    v = COMP.get((d, co, g))
                    if v is not None:
                        est.append(v[0][k]); se.append(v[1][k])
                rk = A.pool(est, se)
                cs_.append(np.nan if rk is None else rk["pooled"])
            cs_ = np.array(cs_)
            comp_rows += [dict(design=d, gene=g, set=k, a=v) for k, v in enumerate(cs_)]
            out.append(dict(
                design=d, gene=g, k_cohorts=ra["k"], n_patients=int(x.n.sum()),
                delta_unadj=ru["pooled"], delta_unadj_ci_lo=ru["ci_lo"], delta_unadj_ci_hi=ru["ci_hi"],
                a=ra["pooled"], a_ci_lo=ra["ci_lo"], a_ci_hi=ra["ci_hi"], a_se_hksj=ra["se_hksj"], a_p_less_hksj=A.one_sided_p(ra, -1),
                a_ieg_only=rai["pooled"], a_ieg_only_ci_lo=rai["ci_lo"], a_ieg_only_ci_hi=rai["ci_hi"],
                b_ieg=rbi["pooled"], b_ieg_ci_lo=rbi["ci_lo"], b_ieg_ci_hi=rbi["ci_hi"],
                beta=rb["pooled"], beta_ci_lo=rb["ci_lo"], beta_ci_hi=rb["ci_hi"], reliability_sb=R, beta_corrected=bc, mean_yhat=my,
                a_corrected=ac, a_corrected_ci_lo=ac_lo, a_corrected_ci_hi=ac_hi, a_corrected_p_less=ac_p,
                comp_q05=np.nanquantile(cs_, 0.05), comp_median=np.nanmedian(cs_), comp_q95=np.nanquantile(cs_, 0.95), comp_sd=np.nanstd(cs_),
                comp_p_a_le=(1 + np.nansum(cs_ <= ra["pooled"])) / (1 + np.isfinite(cs_).sum()),
                tau=ra["tau"], I2=ra["I2"], n_sets=int(np.isfinite(cs_).sum()),
                a428_bulk_a=a428.loc[g, "a"], a428_bulk_delta=a428.loc[g, "delta_unadj"]))
    pooled = pd.DataFrame(out)
    pooled.to_csv(OUT / "pooled.csv", index=False)
    pd.DataFrame(comp_rows).to_csv(OUT / "companions_pooled.csv", index=False)
    rel.to_csv(OUT / "reliability.csv", index=False)

    tests = []
    for hyp, d in (("H431.1", "D1"), ("H431.2", "D2")):
        t = pooled[(pooled.design == d) & pooled.gene.isin(PRIMARY)].copy()
        if t.empty:
            continue
        t["p_holm"] = holm(t.a_p_less_hksj)
        t["p_holm_corrected"] = holm(t.a_corrected_p_less)
        t["a_below_q05"] = t.a < t.comp_q05
        t["a_corrected_below_q05"] = t.a_corrected < t.comp_q05
        t["ci_hi_below_0"] = t.a_ci_hi < 0
        t["ci_hi_below_0_corrected"] = t.a_corrected_ci_hi < 0
        t["holds_registered"] = (t.p_holm < 0.05) & t.a_below_q05
        t["holds_corrected"] = (t.p_holm_corrected < 0.05) & t.a_corrected_below_q05
        t["holds_both"] = t.holds_registered & t.holds_corrected
        t["bulk_deficit_excluded"] = t.a_ci_lo > t.a428_bulk_a          # lower bound above the bulk (A428) adjusted a
        t["bulk_deficit_over_comp_sd"] = t.a428_bulk_a / t.comp_sd
        t.insert(0, "hypothesis", hyp)
        tests.append(t[["hypothesis", "design", "gene", "k_cohorts", "n_patients", "delta_unadj", "a", "a_ci_lo", "a_ci_hi", "a_p_less_hksj",
                        "p_holm", "ci_hi_below_0", "a_corrected", "a_corrected_ci_lo", "a_corrected_ci_hi", "a_corrected_p_less",
                        "p_holm_corrected", "ci_hi_below_0_corrected", "comp_q05", "comp_median", "comp_sd", "a_below_q05",
                        "a_corrected_below_q05", "holds_registered", "holds_corrected", "holds_both", "a428_bulk_a",
                        "bulk_deficit_excluded", "bulk_deficit_over_comp_sd"]])
    if tests:
        pd.concat(tests, ignore_index=True).to_csv(OUT / "tests.csv", index=False)

    # per cancer (descriptive): pooled a, a_ieg_only and unadjusted Delta where >= 2 cohorts, else the single cohort
    pc = []
    for (d, c, g), x in pg.dropna(subset=["a"]).groupby(["design", "cancer", "gene"]):
        ra, ru = (A.pool(x.a, x.se_a), A.pool(x.delta_unadj, x.se_delta_unadj)) if len(x) >= 2 else (None, None)
        if ra is not None and ru is not None:
            pc.append(dict(design=d, cancer=c, gene=g, k_cohorts=len(x), n_patients=int(x.n.sum()), a=ra["pooled"], a_ci_lo=ra["ci_lo"],
                           a_ci_hi=ra["ci_hi"], delta_unadj=ru["pooled"], pooled_by="REML+HKSJ"))
        elif len(x) == 1:
            r = x.iloc[0]
            pc.append(dict(design=d, cancer=c, gene=g, k_cohorts=1, n_patients=int(r.n), a=r.a,
                           a_ci_lo=r.a - 2 * r.se_a, a_ci_hi=r.a + 2 * r.se_a, delta_unadj=r.delta_unadj, pooled_by="single cohort (+-2 SE)"))
    pd.DataFrame(pc).to_csv(OUT / "per_cancer.csv", index=False)

    pd.DataFrame([dict(status="not feasible", reason="A423 stores per-cell calls and clonality scores only (cnv/*.csv.gz: cnv_score, "
                       "clonality, cnv_call), no inferred copy-number profile per segment; the 17p13 / 15q22 segment copy number "
                       "cannot be read without re-running inferCNV (not registered)")]).to_csv(OUT / "copy_number.csv", index=False)
    impl = [
        ("scale", "log2(CPM + 1); CPM on the pseudobulk's own library = sum of its genome-wide counts (canonical symbols)"),
        ("centring", "y_hat: reference-compartment log2 CPM minus the mean of the cohort's reference compartment over its patients "
                     "(no matched GTEx single-cell reference). Consequence: mean y_hat = 0 in every cohort by construction"),
        ("y_hat", "B.yhat_gene (a430): leave-gene-out (13 genes) clocksync.paired projector state, GTEx waveform row of g, log2 units; "
                  "computed in the reference compartment (normal epithelium D1 / D2, normal stroma of the same type D3)"),
        ("regression", "OLS Delta ~ 1 + y_hat + dIEG per cohort (>= 4 patients, df >= 1); pooled REML + HKSJ (a427 via a428.pool); "
                       "a_ieg_only = model without y_hat"),
        ("dIEG", "mean over the IEG genes (A221 list) of the within-cohort z of log2 CPM over target + reference rows of the cohort; "
                 "dIEG = target - reference"),
        ("reliability", f"{B.N_SPLIT} balanced half splits of the 13 genes per cohort, Pearson r across the cohort's patients, Fisher z pooled with "
                        "weights max(n - 3, 1) over the cohorts of the design (n = 4 has weight 1), Spearman-Brown"),
        ("beta_corrected", "pooled beta / reliability_sb; a_corrected = pooled a_ieg_only - beta_corrected * mean over cohorts of mean y_hat; "
                           "interval and p from the HKSJ SE of the registered a, t(k - 1)"),
        ("companions", f"{N_SETS} sets; per cohort and clock gene a random non-clock, non-IEG gene (reference mean log2 CPM > 0) of the same "
                       "decile of the reference mean log2 CPM (deciles over the candidates), drawn with replacement; model with the clock "
                       "gene's own y_hat and dIEG; pooled per set over the same cohorts by REML point estimate; q05 over sets; seed [431, 0]"),
        ("decision", "holds_registered = Holm (2) one-sided HKSJ p (a < 0) < 0.05 and a < companion q05; holds_corrected likewise with a_corrected; "
                     "holds_both = both; ci_hi_below_0 columns give the 95 % HKSJ upper bound < 0"),
        ("cohorts", "D1: A423 split sources with >= 4 patients having both called-normal and called-malignant rows (>= 50 cells each), "
                    "patients with a cancer label in patients.csv; D2 / D3: M.cohort_list() cohorts (A149 estimable + A226), pairs from the "
                    "A149 / A227 tables (>= 50 cells, median UMI >= 1,500 per sample); D2 only where the table carries tumour:malignant "
                    "(copy-number called); cohorts whose epithelial target is the unsplit tumour epithelium are not used"),
        ("D2/D3 cells and UMI", "cells = n_cells of the A149 table row; UMI per cell = depth / n_cells (mean, the median is not stored); D1: stored median UMI"),
        ("counts.csv", "design_cancer / design rows: patient-weighted mean of the cohort medians"),
        ("smoke", str(smoke)),
    ]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done")


if __name__ == "__main__":
    stage_build() if args.stage == "build" else stage_score()
