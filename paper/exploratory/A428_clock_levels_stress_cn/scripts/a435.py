"""A435: what does promoter methylation say about PER1 loss and tumour clock loss?
(registered in paper/docs/registered_experiments.md, A435; one scoring run.)  Data and probe lists: A434 (TCGA HM450, 13 projects,
`output/a434/power/`); A428 pairs and GISTIC; A424 per-pair gain contribution u_i (A304 pairs) and ABSOLUTE purity.

  H435.1 (primary)   PER1 promoter M higher in tumours with PER1 copy loss (GISTIC <= -1) than copy-neutral (0), adjusted for ABSOLUTE
                     purity, per project, pooled (REML, HKSJ, one-sided > 0); above the q95 of the same contrast for the 17p genes
                     with >= 3 promoter probes (each with its own GISTIC state).
  H435.2 (primary)   slope of u_i on the tumour - normal PER1 promoter M difference (z within cancer), adjusted for purity and
                     proliferation, pooled within-cancer regression, Freedman-Lane permutation, one-sided < 0; below the q05 of the
                     same slope for the 200 A434 companions (PER1 normal-methylation decile, probe count).
                     Holm over H435.1-H435.2.
  H435.3 (secondary) mean promoter M over NR3C1, FKBP5, TSC22D3, ZBTB16, KLF9, DUSP1: tumour - normal pooled (one-sided > 0), beyond
                     the q95 of 200 composites of decile / probe-count matched companions of each gene.
  H435.5 (secondary) slope of u_i on epiTOC2 (z within cancer, purity adjusted) < 0 (Freedman-Lane) below the q05 of the same slope
                     for the 200 A304 matched pseudo-clock sets (A424 construction, seed [304, 7, cancer index]).
                     Holm over H435.3, H435.5.
  H435.4 (descriptive: A434 H434.1 failed) CIMP-low PER1 difference.  Descriptive: clock genes, LUMP sensitivity, Cox.

    python -I a435.py [--smoke --out DIR] [--jobs 4] [--perms 10000]

--smoke: beta values, expression and u_i replaced by Gaussian / uniform noise (GISTIC, ABSOLUTE, survival and barcodes real);
writes to --out only and prints no estimate."""
import argparse
import gzip
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a435")
ap.add_argument("--jobs", type=int, default=4)
ap.add_argument("--perms", type=int, default=10_000)
ap.add_argument("--sets", type=int, default=200)
args = ap.parse_args()
args.jobs = min(args.jobs, 4)
SMOKE = args.smoke
OUT = args.out
if SMOKE:
    assert OUT != HERE.parent / "output" / "a435", "--smoke needs --out DIR"
OUT.mkdir(parents=True, exist_ok=True)
A304S = HERE.parents[1] / "A304_cancer_gain_departure" / "scripts"
sys.argv = ["a434", "--stage", "score", "--jobs", "4"]       # a434 / a428 parse sys.argv at import; neither runs anything here
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(A304S))
import a434 as M4  # noqa: E402
import a428 as A  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from scipy import stats  # noqa: E402

A.args.smoke = SMOKE                       # A428 Proj: expression -> noise in smoke
import a424 as U  # noqa: E402  (A424: per-pair contribution, Design, Freedman-Lane)
import lib_a304 as L  # noqa: E402
from a427 import holm, random_effects  # noqa: E402
from common.paths import DATA  # noqa: E402

PROJECTS, GENES = A.PROJECTS, A.GENES
POW = HERE.parent / "output" / "a434" / "power"
METH = DATA / "tcga_methylation"
CACHE = METH / "cache_a435"; CACHE.mkdir(exist_ok=True)
GC = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9", "DUSP1"]
H3_GENES = ["NR3C1"] + GC
CIMP = ["CACNA1G", "IGF2", "NEUROG1", "RUNX3", "SOCS1"]
CIMP_BETA = 0.3
MIN_ARM, MIN_PAIRS, MIN_PROJ, MIN_NORMALS = 5, 3, 8, 5
SEED = zlib.crc32(b"A435")
CDR = DATA / "tcga" / "cdr" / "TCGA-CDR-SupplementalTableS1.xlsx"
GMT = DATA / "reference" / "h.all.v2024.1.Hs.symbols.gmt"
say = A.say
T0 = time.time()


# ---- helpers -------------------------------------------------------------------------------------------------------------------
def ids(p):
    tum, nor = M4.split_samples(M4.header(p))
    return tum, nor


def first_normal(nor):
    d = {}
    for s in sorted(nor):
        d.setdefault(M4.patient(s), s)
    return d


def vec_diff(M: pd.Series, tum, nor_of: dict):
    """tumour - own normal M over the given tumour ids (NaN where either is missing)."""
    t = np.array([M.get(s, np.nan) for s in tum])
    n = np.array([M.get(nor_of.get(M4.patient(s)), np.nan) for s in tum])
    return t - n


def pool_est(est, se, min_k=2):
    est, se = np.asarray(est, float), np.asarray(se, float)
    m = np.isfinite(est) & np.isfinite(se) & (se > 0)
    return random_effects(est[m], se[m]) if m.sum() >= min_k else None


def p_one(r, sign):
    t = r["pooled"] / r["se_hksj"]
    return float(stats.t.cdf(t, r["k"] - 1) if sign < 0 else stats.t.sf(t, r["k"] - 1))


def diff_est(d):
    d = d[np.isfinite(d)]
    return (d.mean(), d.std(ddof=1) / np.sqrt(len(d)), len(d)) if len(d) >= MIN_PAIRS else (np.nan, np.nan, len(d))


def pooled_diff(vecs: dict):
    """vecs: project -> paired difference array; pooled by REML (>= 8 projects for companions is applied by the caller)."""
    e = [diff_est(v) for v in vecs.values()]
    return pool_est([x[0] for x in e], [x[1] for x in e])


def comp_summary(pooled: np.ndarray):
    x = pooled[np.isfinite(pooled)]
    return dict(n_comp=len(x), comp_median=float(np.median(x)), comp_q05=float(np.quantile(x, .05)), comp_q95=float(np.quantile(x, .95)))


def gene_beta(B, ann, genes):
    ok = B.index[B.isna().mean(axis=1) <= M4.MAX_MISSING]
    sub = ann[ann.probe.isin(ok) & ann.gene.isin(genes) & ~ann.masked_zhou]
    return {g: B.loc[d.probe.unique()].mean(axis=0) for g, d in sub.groupby("gene")}


# ---- phase 1: fixed gene sets from the raw matrices ----------------------------------------------------------------------------
def raw_job(task):
    p, ann, probes, epi, lump = task
    rng = np.random.default_rng(zlib.crc32(p.encode()) ^ 435)
    parts = []
    for ch in pd.read_csv(M4.RAW / f"TCGA-{p}.HumanMethylation450.gz", sep="\t", index_col=0, chunksize=30000, dtype=M4.DTYPE):
        ch = ch[ch.index.isin(probes)]
        if SMOKE:
            ch = pd.DataFrame(rng.uniform(size=ch.shape).astype(np.float32), index=ch.index, columns=ch.columns)
        parts.append(ch)
    B = pd.concat(parts)
    genes = set(ann.gene)
    M = M4.promoter_matrix(B, ann, genes)
    Bg = pd.DataFrame(gene_beta(B, ann, set(CIMP))).T
    ok = B.index[B.isna().mean(axis=1) <= M4.MAX_MISSING]
    e = epi[epi.probe.isin(ok) & epi.kept]
    be = B.loc[e.probe.to_numpy()].to_numpy(np.float64)
    tnsc = 2 * np.nanmean((be - e.beta0.to_numpy()[:, None]) / (e.delta.to_numpy()[:, None] * (1 - e.beta0.to_numpy()[:, None])), axis=0)
    l = lump[lump.probe.isin(ok) & lump.kept]
    lp = np.nanmean(B.loc[l.probe.to_numpy()].to_numpy(np.float64), axis=0) / 0.85
    return p, dict(M=M, Bcimp=Bg, epi=pd.Series(tnsc, index=B.columns), lump=pd.Series(np.clip(lp, 0, 1), index=B.columns),
                   n_epi=len(e), n_lump=len(l))


def comp_job(task):
    p, ann, genes = task
    B = M4.load_cache(p)
    if SMOKE:
        B = pd.DataFrame(np.random.default_rng(zlib.crc32(p.encode()) ^ 7).uniform(size=B.shape).astype(np.float32), index=B.index, columns=B.columns)
    return p, M4.promoter_matrix(B, ann, genes).astype(np.float32)


# ---- GISTIC --------------------------------------------------------------------------------------------------------------------
def read_gistic(genes: set, samples: list):
    f = CACHE / "gistic.npz"
    key = zlib.crc32(("|".join(sorted(genes)) + "#" + "|".join(samples)).encode())
    if f.exists() and int(np.load(f)["key"]) == key:
        z = np.load(f, allow_pickle=False)
        return pd.DataFrame(z["cn"], index=z["names"], columns=z["samples"])
    rows, names = [], []
    with gzip.open(A.XENA, "rt") as h:
        head = h.readline().rstrip("\n").split("\t")
        pos = {s: i for i, s in enumerate(head)}
        idx = np.array([pos.get(s, -1) for s in samples]); have = idx >= 0
        for line in h:
            g = line[:line.index("\t")]
            if g in genes:
                v = line.rstrip("\n").split("\t")
                r = np.full(len(samples), np.nan, np.float32)
                r[have] = [float(v[i]) if v[i] != "" else np.nan for i in idx[have]]
                names.append(g); rows.append(r)
    np.savez_compressed(f, names=np.array(names), cn=np.array(rows), samples=np.array(samples), key=key)
    return pd.DataFrame(np.array(rows), index=names, columns=samples)


def loss_contrast(M: pd.Series, cn: pd.Series, pur: pd.Series, tum):
    """OLS of promoter M on [1, loss, ABSOLUTE purity] over tumours; loss = GISTIC <= -1, neutral = 0 (gains dropped)."""
    cnv = cn.reindex(tum).to_numpy(); y = M.reindex(tum).to_numpy(); pu = pur.reindex(tum).to_numpy()
    m = np.isfinite(cnv) & np.isfinite(y) & np.isfinite(pu) & ((cnv <= -1) | (cnv == 0))
    loss = (cnv[m] <= -1).astype(float)
    if loss.sum() < MIN_ARM or (1 - loss).sum() < MIN_ARM:
        return None
    X = np.column_stack([np.ones(m.sum()), loss, pu[m]])
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ X.T @ y[m]; r = y[m] - X @ b
    se = np.sqrt(np.diag(XtXi) * (r @ r) / (m.sum() - 3))
    return dict(est=b[1], se=se[1], n=int(m.sum()), n_loss=int(loss.sum()))


# ---- u_i regressions (A424 model form) -----------------------------------------------------------------------------------------
def slope_model(u, x, covs, g, mask, n_perm=0, rng=None, min_c=U.MIN_CANCER):
    """Pooled within-cancer slope of u on x given covs (z within cancer among the used pairs, cancer intercepts); (slope, p less)."""
    m = mask & np.isfinite(x) & np.isfinite(u) & np.all([np.isfinite(c) for c in covs], axis=0)
    for k in np.unique(g[m]):
        if (m & (g == k)).sum() < min_c:
            m &= g != k
    if m.sum() < 3 * len(covs) + 10:
        return np.nan, np.nan
    gk = g[m]
    xd = U.demean(U.zwithin(np.where(m, x, np.nan), g)[m], gk)
    Z = np.column_stack([U.demean(U.zwithin(np.where(m, c, np.nan), g)[m], gk) for c in covs])
    return U.fl_general(U.demean(u[m], gk), xd, Z, gk, n_perm, rng)


def cancer_slopes(u, x, covs, g, names, mask):
    rows = []
    for k, nm in enumerate(names):
        m = mask & (g == k) & np.isfinite(x) & np.isfinite(u) & np.all([np.isfinite(c) for c in covs], axis=0)
        if m.sum() < U.MIN_CANCER:
            rows.append(dict(cancer=nm, n=int(m.sum()))); continue
        z = lambda v: (v[m] - v[m].mean()) / v[m].std(ddof=1)
        X = np.column_stack([np.ones(m.sum()), z(x)] + [z(c) for c in covs])
        b, *_ = np.linalg.lstsq(X, u[m], rcond=None); r = u[m] - X @ b
        se = np.sqrt(np.diag(np.linalg.inv(X.T @ X) * (r @ r) / (m.sum() - X.shape[1])))
        rows.append(dict(cancer=nm, n=int(m.sum()), slope=b[1], se=se[1]))
    return pd.DataFrame(rows)


# ---- main ----------------------------------------------------------------------------------------------------------------------
def main():
    ann = M4.annotation()
    lists = {k: pd.read_csv(POW / f"probes_{k}.csv") for k in ("17p_genes", "epiTOC2", "LUMP", "clock14_RORA", "glucocorticoid", "cimp")}
    g17 = sorted(set(lists["17p_genes"].gene))
    fixed = list(GENES) + H3_GENES + CIMP + g17
    ann_f = ann[ann.gene.isin(fixed)]
    probes = set(ann_f.probe) | set(lists["epiTOC2"].probe) | set(lists["LUMP"].probe)
    epi = lists["epiTOC2"]; lump = lists["LUMP"]
    say("fixed genes", len(fixed), "probes", len(probes))
    with ProcessPoolExecutor(args.jobs) as ex:
        R = {}
        for p, r in ex.map(raw_job, [(p, ann_f, probes, epi, lump) for p in PROJECTS]):
            R[p] = r; say("raw", p, f"{(time.time() - T0) / 60:.1f} min")
    TN = {p: ids(p) for p in PROJECTS}
    NF = {p: first_normal(TN[p][1]) for p in PROJECTS}

    # ---- normal-methylation score and decile of every fixed target; companions
    pool = pd.read_csv(POW / "companion_pool.csv")
    def nscore(g):
        v = [R[p]["M"].loc[g, TN[p][1]].mean() for p in PROJECTS if len(TN[p][1]) >= MIN_NORMALS and g in R[p]["M"].index]
        return float(np.nanmean(v))
    def decile(v):
        return min(int((pool.normal_M < v).sum() * 10 // len(pool)) + 1, 10)
    rng = np.random.default_rng([435, 3])
    comp14 = pd.read_csv(POW / "companions.csv")
    d_per1 = decile(nscore("PER1"))
    c_per1 = comp14[(comp14.target == "PER1") & (comp14.decile == d_per1)].companion.tolist()
    excl = set(H3_GENES) | set(CIMP)
    pool_f = pool[~pool.gene.isin(excl)]
    c_h3, dec_h3 = {}, {}
    for g in H3_GENES:
        k = int(ann[(ann.gene == g) & ~ann.masked_zhou].probe.nunique())
        dec_h3[g] = decile(nscore(g))
        pk = M4.pick_companions(pool_f, k, rng)
        c_h3[g] = pk[pk.decile == dec_h3[g]].companion.tolist()
    pd.DataFrame([dict(target="PER1", decile=d_per1, n=len(c_per1))] + [dict(target=g, decile=dec_h3[g], n=len(c_h3[g])) for g in H3_GENES]
                 ).to_csv(OUT / "companion_deciles.csv", index=False)
    union = sorted(set(c_per1) | {c for v in c_h3.values() for c in v})
    ann_c = ann[~ann.masked_zhou]
    with ProcessPoolExecutor(args.jobs) as ex:
        C = {}
        for p, m in ex.map(comp_job, [(p, ann_c[ann_c.gene.isin(union)], set(union)) for p in PROJECTS]):
            C[p] = m; say("companions", p, f"{(time.time() - T0) / 60:.1f} min")

    # ---- covariates and data layers
    ab = U.load_absolute()
    allt = sorted({s for p in PROJECTS for s in TN[p][0]})
    Ps = {p: A.Proj(p, np.random.default_rng(435)) for p in PROJECTS}
    a428_samp = sorted({s for p in PROJECTS for s in Ps[p].sample})
    gist = read_gistic(set(g17) | {"PER1"}, sorted(set(allt) | set(a428_samp)))
    rows_pp = []

    # ---- H435.1: two hits at 17p13
    def contrast_all(gene_rows):
        out = {}
        for g, Mdict in gene_rows.items():
            est, se = [], []
            if g not in gist.index:
                continue
            for p in PROJECTS:
                if g in R[p]["M"].index:
                    r = loss_contrast(R[p]["M"].loc[g], gist.loc[g], ab, TN[p][0])
                    est.append(np.nan if r is None else r["est"]); se.append(np.nan if r is None else r["se"])
                    if g == "PER1":
                        rows_pp.append(dict(hypothesis="H435.1", project=p, **(r or {})))
                else:
                    est.append(np.nan); se.append(np.nan)
            out[g] = pool_est(est, se, 2 if g == "PER1" else MIN_PROJ)
        return out
    cont = contrast_all({g: None for g in ["PER1"] + g17})
    r1 = cont["PER1"]
    c17 = pd.DataFrame([dict(gene=g, pooled=r["pooled"], k=r["k"]) for g, r in cont.items() if g != "PER1" and r is not None])
    c17.to_csv(OUT / "companions_h435_1_17p.csv", index=False)
    q1 = comp_summary(c17.pooled.to_numpy())
    T = [dict(hypothesis="H435.1", family="primary", estimate=r1["pooled"], ci_lo=r1["ci_lo"], ci_hi=r1["ci_hi"], k=r1["k"],
              p=p_one(r1, +1), tau=r1["tau"], I2=r1["I2"], **q1, threshold=q1["comp_q95"], direction=">0 and > q95")]

    # ---- A424 design: pairs, u_i, covariates
    samples = L.sh.load_tcga(); states = L.q.tcga_states(); ann424 = L.annotations(samples)
    cells, D = U.setup(samples, states, ann424, L.CANCERS)
    u_all = U.contrib_all(cells)
    if SMOKE:
        u_all = np.random.default_rng(435).normal(size=len(u_all))
    cancers = D.names
    pt_tum, pt_nor, pt_proj = [], [], []
    for c in cells:
        case, _ = L.sh.pair_frames(samples, c["cancer"])
        tb = case.barcode.loc[c["ann"].index].str[:15].to_numpy()
        pt_tum += list(tb); pt_proj += [c["cancer"]] * len(tb)
    pt_tum = np.array(pt_tum); pt_proj = np.array(pt_proj)
    g = D.g; prolif = D.t.prolif.to_numpy(float); purity = D.t.purity.to_numpy(float); okd = D.ok.copy()
    has_meth = np.array([c in PROJECTS for c in pt_proj])
    def pair_x(Mget):
        x = np.full(len(pt_tum), np.nan)
        for p in PROJECTS:
            i = np.flatnonzero(pt_proj == p)
            if len(i) and Mget(p) is not None:
                x[i] = vec_diff(Mget(p), pt_tum[i], NF[p])
        return x
    pdiff = pair_x(lambda p: R[p]["M"].loc["PER1"])
    rng2 = np.random.default_rng([435, 2])
    base = okd & has_meth
    s2, p2 = slope_model(u_all, pdiff, [purity, prolif], g, base, args.perms, rng2)
    comp_x = {c_: pair_x(lambda p, c_=c_: C[p].loc[c_] if c_ in C[p].index else None) for c_ in c_per1}
    cs2 = np.array([slope_model(u_all, comp_x[c_], [purity, prolif], g, base)[0] for c_ in c_per1])
    pd.DataFrame(dict(gene=c_per1, slope=cs2)).to_csv(OUT / "companions_h435_2.csv", index=False)
    q2 = comp_summary(cs2)
    # CI of the pooled slope: per-cancer slopes pooled (REML) for the interval; the test is the permutation p
    pc2 = cancer_slopes(u_all, pdiff, [purity, prolif], g, cancers, base); pc2.to_csv(OUT / "per_cancer_h435_2.csv", index=False)
    rp = pool_est(pc2.slope.to_numpy() if "slope" in pc2 else [], pc2.se.to_numpy() if "se" in pc2 else [])
    T.append(dict(hypothesis="H435.2", family="primary", estimate=s2, ci_lo=rp["ci_lo"] if rp else np.nan, ci_hi=rp["ci_hi"] if rp else np.nan,
                  k=int(pc2.slope.notna().sum()) if "slope" in pc2 else 0, p=p2, n_pairs=int(np.isfinite(pdiff[base]).sum()), **q2,
                  threshold=q2["comp_q05"], direction="<0 and < q05"))

    # ---- H435.3: NR3C1 + glucocorticoid-target composite
    def comp3(Mf):
        vec = {p: vec_diff(Mf(p), TN[p][0], NF[p]) for p in PROJECTS if len(TN[p][1]) >= MIN_PAIRS}
        return pooled_diff(vec), vec
    comp_fix = lambda p: R[p]["M"].reindex(H3_GENES).mean(axis=0)
    r3, vec3 = comp3(comp_fix)
    sets3 = []
    for k in range(args.sets):
        def Mk(p, k=k):
            rows = [C[p].loc[c_h3[g_][k]] for g_ in H3_GENES if k < len(c_h3[g_]) and c_h3[g_][k] in C[p].index]
            return pd.concat(rows, axis=1).mean(axis=1) if rows else pd.Series(dtype=float)
        rk, _ = comp3(Mk)
        sets3.append(rk["pooled"] if rk and rk["k"] >= MIN_PROJ else np.nan)
    sets3 = np.array(sets3)
    pd.DataFrame(dict(set=range(len(sets3)), pooled=sets3)).to_csv(OUT / "companions_h435_3.csv", index=False)
    q3 = comp_summary(sets3)
    T.append(dict(hypothesis="H435.3", family="secondary", estimate=r3["pooled"], ci_lo=r3["ci_lo"], ci_hi=r3["ci_hi"], k=r3["k"], p=p_one(r3, +1),
                  tau=r3["tau"], I2=r3["I2"], **q3, threshold=q3["comp_q95"], direction=">0 and > q95"))
    for p, v in vec3.items():
        e = diff_est(v); rows_pp.append(dict(hypothesis="H435.3", project=p, est=e[0], se=e[1], n=e[2]))
    # per gene (descriptive): own companions q95
    gdesc = []
    for g_ in H3_GENES:
        r = pooled_diff({p: vec_diff(R[p]["M"].loc[g_], TN[p][0], NF[p]) for p in PROJECTS if len(TN[p][1]) >= MIN_PAIRS})
        cc = []
        for c_ in c_h3[g_]:
            rr = pooled_diff({p: vec_diff(C[p].loc[c_], TN[p][0], NF[p]) for p in PROJECTS if len(TN[p][1]) >= MIN_PAIRS and c_ in C[p].index})
            cc.append(rr["pooled"] if rr and rr["k"] >= MIN_PROJ else np.nan)
        gdesc.append(dict(gene=g_, pooled=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], k=r["k"], p_greater=p_one(r, +1), decile=dec_h3[g_],
                          **comp_summary(np.array(cc))))
    pd.DataFrame(gdesc).to_csv(OUT / "desc_h435_3_genes.csv", index=False)
    # slopes of the per-pair NR3C1 methylation difference on dGC score and dPER1 (A428 pairs with a methylation pair)
    hall = {}
    for line in open(GMT):
        f = line.rstrip("\n").split("\t"); hall[f[0]] = [x for x in f[2:] if x not in set(GENES)]
    sl = []
    for p in PROJECTS:
        P = Ps[p]
        if len(TN[p][1]) < MIN_PAIRS:
            continue
        dn = vec_diff(R[p]["M"].loc["NR3C1"], P.sample, NF[p])
        both = np.concatenate([P.tum, P.nor]); mu, sd = both.mean(0), both.std(0); sd = np.where(sd > 0, sd, np.nan)
        zT, zR = (P.tum[P.pt] - mu) / sd, (P.nor[P.pn] - mu) / sd
        ix = [P.genes.get_loc(x) for x in GC if x in P.genes]
        dgc = np.nanmean(zT[:, ix], axis=1) - np.nanmean(zR[:, ix], axis=1)
        dper = P.delta[:, P.clock[list(GENES).index("PER1")]]
        for nm, yv in (("dGC_score", dgc), ("dPER1_log2", dper)):
            m = np.isfinite(dn) & np.isfinite(yv)
            if m.sum() >= 10:
                x = (dn[m] - dn[m].mean()) / dn[m].std(ddof=1)
                r = stats.linregress(x, yv[m]); sl.append(dict(project=p, outcome=nm, n=int(m.sum()), slope_per_sd=r.slope, se=r.stderr))
    sl = pd.DataFrame(sl)
    pooled_sl = []
    for nm, d in sl.groupby("outcome"):
        r = pool_est(d.slope_per_sd, d.se)
        pooled_sl.append(dict(project="pooled", outcome=nm, n=int(d.n.sum()), slope_per_sd=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], k=r["k"]))
    pd.concat([sl, pd.DataFrame(pooled_sl)]).to_csv(OUT / "desc_h435_3_slopes.csv", index=False)

    # ---- H435.5: epiTOC2
    epi_s = pd.concat([R[p]["epi"] for p in PROJECTS])
    epi_x = np.array([epi_s.get(s, np.nan) for s in pt_tum])
    rng5 = np.random.default_rng([435, 5])
    s5, p5 = slope_model(u_all, epi_x, [purity], g, base, args.perms, rng5)
    if SMOKE:
        per_c = {c: [np.zeros(int((g == i).sum())) for _ in range(args.sets)] for i, c in enumerate(cancers)}
    else:
        per_c = dict(zip(cancers, Parallel(n_jobs=args.jobs)(delayed(U.companion_u)(c, ann424[c], args.sets, samples) for c in cancers)))
    cs5 = []
    for j in range(args.sets):
        u = np.concatenate([per_c[c][j] for c in cancers])
        if SMOKE:
            u = np.random.default_rng([435, 9, j]).normal(size=len(u))
        cs5.append(slope_model(u, epi_x, [purity], g, base)[0])
    cs5 = np.array(cs5)
    pd.DataFrame(dict(set=range(len(cs5)), slope=cs5)).to_csv(OUT / "companions_h435_5.csv", index=False)
    q5 = comp_summary(cs5)
    pc5 = cancer_slopes(u_all, epi_x, [purity], g, cancers, base); pc5.to_csv(OUT / "per_cancer_h435_5.csv", index=False)
    rp5 = pool_est(pc5.slope.to_numpy(), pc5.se.to_numpy()) if "slope" in pc5 else None
    T.append(dict(hypothesis="H435.5", family="secondary", estimate=s5, ci_lo=rp5["ci_lo"] if rp5 else np.nan, ci_hi=rp5["ci_hi"] if rp5 else np.nan,
                  k=int(pc5.slope.notna().sum()), p=p5, n_pairs=int(np.isfinite(epi_x[base]).sum()), **q5, threshold=q5["comp_q05"], direction="<0 and < q05"))

    # ---- Holm per family, holds
    T = pd.DataFrame(T)
    for fam in ("primary", "secondary"):
        i = T.family == fam
        T.loc[i, "p_holm"] = holm(T.loc[i, "p"].to_numpy())
    T["holds"] = [(r.p_holm < 0.05) and ((r.estimate > r.threshold) if r.direction.startswith(">") else (r.estimate < r.threshold)) and
                  ((r.estimate > 0) if r.direction.startswith(">") else (r.estimate < 0)) for r in T.itertuples()]
    T.to_csv(OUT / "tests.csv", index=False)
    pd.DataFrame(rows_pp).to_csv(OUT / "per_project.csv", index=False)

    # ---- descriptive: clock genes tumour - normal
    dr = []
    for g_ in GENES:
        vecs = {}
        for p in PROJECTS:
            if len(TN[p][1]) >= MIN_PAIRS and g_ in R[p]["M"].index:
                v = vec_diff(R[p]["M"].loc[g_], TN[p][0], NF[p]); vecs[p] = v
                e = diff_est(v); dr.append(dict(gene=g_, project=p, n_pairs=e[2], mean_diff=e[0], se=e[1]))
        r = pooled_diff(vecs)
        if r is None:
            dr.append(dict(gene=g_, project="pooled", n_pairs=0)); continue
        dr.append(dict(gene=g_, project="pooled", n_pairs=sum(diff_est(v)[2] for v in vecs.values()), mean_diff=r["pooled"], se=r["se_hksj"],
                       ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], k=r["k"], p_greater=p_one(r, +1), tau=r["tau"], I2=r["I2"]))
    pd.DataFrame(dr).to_csv(OUT / "desc_clock_genes.csv", index=False)

    # ---- descriptive H435.4 (CIMP) and PER1 vs epiTOC2 / CIMP count
    cimp_rows, vec_low, comp_low = [], {}, {c_: {} for c_ in c_per1}
    cor_rows = []
    for p in PROJECTS:
        Bg = R[p]["Bcimp"]
        cnt = (Bg.reindex(CIMP) >= CIMP_BETA).sum(axis=0)
        n_genes = Bg.reindex(CIMP).notna().sum(axis=0)
        tum, _ = TN[p]
        high = cnt.reindex(tum) >= 3
        cimp_rows.append(dict(project=p, n_tumours=len(tum), n_cimp_high=int(high.sum()), n_cimp_low=int((~high).sum()), genes_present=int(Bg.shape[0])))
        if len(TN[p][1]) >= MIN_PAIRS:
            lowt = [s for s in tum if not high.get(s, True)]
            vec_low[p] = vec_diff(R[p]["M"].loc["PER1"], lowt, NF[p])
            for c_ in c_per1:
                if c_ in C[p].index:
                    comp_low[c_][p] = vec_diff(C[p].loc[c_], lowt, NF[p])
        m1 = R[p]["M"].loc["PER1"].reindex(tum).to_numpy(); ee = R[p]["epi"].reindex(tum).to_numpy(); cc = cnt.reindex(tum).to_numpy(float)
        for nm, xv in (("epiTOC2", ee), ("CIMP_count", cc)):
            m = np.isfinite(m1) & np.isfinite(xv)
            if m.sum() >= 10:
                r_ = stats.spearmanr(m1[m], xv[m])[0]
                cor_rows.append(dict(project=p, x=nm, n=int(m.sum()), spearman=r_, z=np.arctanh(r_), se_z=1 / np.sqrt(m.sum() - 3)))
    cr = pd.DataFrame(cor_rows)
    pooled_c = []
    for nm, d in cr.groupby("x"):
        r = pool_est(d.z, d.se_z); pooled_c.append(dict(project="pooled", x=nm, n=int(d.n.sum()), spearman=np.tanh(r["pooled"]),
                                                       ci_lo=np.tanh(r["ci_lo"]), ci_hi=np.tanh(r["ci_hi"]), k=r["k"]))
    pd.concat([cr, pd.DataFrame(pooled_c)]).to_csv(OUT / "desc_per1_vs_epitoc2_cimp.csv", index=False)
    rl = pooled_diff(vec_low)
    cl = np.array([(lambda r: r["pooled"] if r and r["k"] >= MIN_PROJ else np.nan)(pooled_diff(v)) for v in comp_low.values()])
    h4 = pd.DataFrame([dict(item="PER1 tumour-normal in CIMP-low tumours (pooled)", **({} if rl is None else dict(
        estimate=rl["pooled"], ci_lo=rl["ci_lo"], ci_hi=rl["ci_hi"], k=rl["k"], p_greater=p_one(rl, +1))), **comp_summary(cl) if np.isfinite(cl).any() else {})])
    pd.concat([pd.DataFrame(cimp_rows), h4]).to_csv(OUT / "desc_h435_4_cimp.csv", index=False)

    # ---- descriptive: LUMP sensitivity (A424 and A428)
    lump_s = pd.concat([R[p]["lump"] for p in PROJECTS])
    lp = np.array([lump_s.get(s, np.nan) for s in pt_tum])
    mask_l = okd & has_meth & np.isfinite(lp)
    mask_a = okd & has_meth & np.isfinite(purity)
    rngl = np.random.default_rng([435, 7])
    dl = []
    for nm, pur_v, mk in (("ABSOLUTE", purity, mask_l), ("LUMP", lp, mask_l)):
        s1, q1_ = slope_model(u_all, prolif, [pur_v], g, mk, args.perms, rngl)
        s2_, q2_ = slope_model(u_all, pur_v, [prolif], g, mk, args.perms, rngl)
        dl.append(dict(analysis="A424", purity=nm, slope_prolif=s1, p_prolif=q1_, slope_purity=s2_, p_purity=q2_, n_pairs=int(mk.sum())))
    rr = np.corrcoef(lp[mask_l], purity[mask_l])[0, 1]
    for r in dl:
        r["r_lump_absolute"] = rr
    ap_, lq = [], []
    for p in PROJECTS:
        P = Ps[p]; j = list(GENES).index("PER1")
        cn = gist.loc["PER1"].reindex(P.sample).to_numpy()
        a_pur = ab.reindex(P.sample).to_numpy(); l_pur = lump_s.reindex(P.sample).to_numpy()
        keep = np.isfinite(cn) & np.isfinite(a_pur) & np.isfinite(l_pur)
        if keep.sum() < 10:
            continue
        y = P.delta[keep][:, P.clock[j]]; di = P.dieg[keep]
        for nm, pv in (("ABSOLUTE", a_pur), ("LUMP", l_pur)):
            f = A.fit(y, di, cn[keep], extra=1 - pv[keep])
            if f:
                ap_.append(dict(project=p, purity=nm, n=int(keep.sum()), a=f["a"], se_a=f["se_a"]))
    ap_ = pd.DataFrame(ap_)
    for nm, d in ap_.groupby("purity"):
        r = pool_est(d.a, d.se_a)
        dl.append(dict(analysis="A428 PER1 pure-tumour deficit a", purity=nm, a_pooled=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], k=r["k"],
                       n_pairs=int(d.n.sum())))
    pd.DataFrame(dl).to_csv(OUT / "desc_lump.csv", index=False)
    ap_.to_csv(OUT / "desc_lump_a428_per_project.csv", index=False)

    # ---- Cox: overall survival (TCGA-CDR), PER1 promoter methylation, stratified by project
    import statsmodels.api as sm
    cdr = pd.read_excel(CDR, sheet_name="TCGA-CDR").set_index("bcr_patient_barcode")[["OS", "OS.time"]]
    cx = []
    gm = {}
    for line in open(GMT):
        f = line.rstrip("\n").split("\t")
        if f[0] == "HALLMARK_G2M_CHECKPOINT":
            gm = [x for x in f[2:] if x not in set(GENES)]
    for p in PROJECTS:
        P = Ps[p]
        both = np.concatenate([P.tum, P.nor]); mu, sd = both.mean(0), both.std(0); sd = np.where(sd > 0, sd, np.nan)
        ix = [P.genes.get_loc(x) for x in gm if x in P.genes]
        g2m = np.nanmean(((P.tum - mu) / sd)[:, ix], axis=1)
        tid = pd.Series(g2m, index=[s[:15] for s in np.load(A.CACHE221 / f"{p}.npz")["tum_sample"]])
        tid = tid[~tid.index.duplicated()]
        tum = TN[p][0]
        d = pd.DataFrame(dict(per1=R[p]["M"].loc["PER1"].reindex(tum).to_numpy(), g2m=tid.reindex(tum).to_numpy(),
                              purity=ab.reindex(tum).to_numpy()), index=tum)
        d["patient"] = [M4.patient(s) for s in tum]
        d = d[~d.patient.duplicated()].join(cdr, on="patient")
        d[["OS", "OS.time"]] = d[["OS", "OS.time"]].apply(pd.to_numeric, errors="coerce")
        d = d.dropna()
        d["project"] = p
        cx.append(d)
    cx = pd.concat(cx)
    for c_ in ("per1", "g2m", "purity"):
        cx[c_ + "_z"] = cx.groupby("project")[c_].transform(lambda v: (v - v.mean()) / v.std(ddof=1))
    rows = []
    for nm, cols in (("PER1 only", ["per1_z"]), ("PER1 + proliferation (G2M) + ABSOLUTE purity", ["per1_z", "g2m_z", "purity_z"])):
        mod = sm.PHReg(cx["OS.time"].to_numpy(float), cx[cols].to_numpy(float), status=cx["OS"].to_numpy(float), strata=cx.project.to_numpy()).fit()
        ci = mod.conf_int()
        rows.append(dict(model=nm, term="PER1 promoter M (per SD within project)", hr=float(np.exp(mod.params[0])), ci_lo=float(np.exp(ci[0, 0])),
                         ci_hi=float(np.exp(ci[0, 1])), p_two_sided=float(mod.pvalues[0]), n=len(cx), events=int(cx.OS.sum())))
    pd.DataFrame(rows).to_csv(OUT / "cox.csv", index=False)

    impl = [
        ("H435.1 contrast", "per project OLS of promoter M on [1, loss, ABSOLUTE purity] over tumours with methylation, GISTIC and purity; loss = GISTIC <= -1, neutral = 0, gains dropped; "
                            f">= {MIN_ARM} per arm; pooled REML + HKSJ, one-sided p; 17p genes (319, A434 list) with a GISTIC row and >= {MIN_PROJ} projects; threshold = q95 of their pooled contrasts; PER1 itself is not a 17p companion"),
        ("H435.2", "pairs = A424 pairs (D.ok: ABSOLUTE purity and proliferation) in projects with methylation (BLCA has none) whose tumour and patient's first normal have PER1 M; "
                   f"cancers with < {U.MIN_CANCER} such pairs dropped; x = tumour - normal PER1 M, z within cancer; covariates ABSOLUTE purity and A127 proliferation (z); Freedman-Lane {args.perms} perms seed [435, 2]; "
                   "CI = REML pooling of per-cancer slopes (descriptive; the test is the permutation); companions = the 200 A434 companions of PER1's decile, same model"),
        ("H435.3", "composite = mean promoter M of NR3C1, FKBP5, TSC22D3, ZBTB16, KLF9, DUSP1 per sample; tumour - own normal, pooled over projects with >= 3 pairs (REML, HKSJ, one-sided); "
                   "companions: for each gene 200 genes of its own normal decile and probe count (A434 pick_companions, seed [435, 3], the six genes and the CIMP panel excluded); set k = k-th companion of each gene; "
                   f">= {MIN_PROJ} projects; q95. Per gene tests are descriptive (desc_h435_3_genes.csv)"),
        ("H435.3 slopes", "per project OLS of the A428-pair dGC score (mean z of the five targets, A433 definition) and of PER1 Delta log2 on the NR3C1 methylation difference (z within project), pooled REML; descriptive"),
        ("H435.4", "descriptive (H434.1 failed): CIMP-high = >= 3 of 5 genes with mean promoter beta >= 0.3 (kept probes); PER1 difference in CIMP-low tumours vs their own normal; companions of PER1's decile on the same pairs"),
        ("H435.5", f"epiTOC2 = 2 * mean over kept CpGs ((beta - beta0) / (delta (1 - beta0))), beta, probes with <= 20 % missing in the project; u on epiTOC2 (z within cancer) given ABSOLUTE purity; Freedman-Lane {args.perms} perms seed [435, 5]; "
                   "companions = slopes of the 200 A304 matched pseudo-clock sets' u (A424 companion_u, seed [304, 7, cancer index]) on the same epiTOC2 vector and purity; q05"),
        ("Holm", "primary: H435.1, H435.2; secondary: H435.3, H435.5. holds = Holm p < 0.05 and estimate beyond the companion threshold (q95 / q05) on the registered side"),
        ("LUMP", "mean beta of the 43 kept LUMP CpGs / 0.85 clipped to [0, 1] (Aran 2015; the 0.85 scaling recalled, not verified); A424: H424.1 / H424.2 slopes with LUMP vs ABSOLUTE on the same pairs; "
                 "A428: PER1 pure-tumour deficit with covariate 1 - purity on pairs having both"),
        ("Cox", "statsmodels PHReg, OS and OS.time of TCGA-CDR, one tumour per patient, strata = project, PER1 promoter M and G2M (Hallmark, 14 clock genes removed, z over tumours + normals of the project) and ABSOLUTE purity z within project"),
        ("smoke", str(SMOKE)),
    ]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done", f"{(time.time() - T0) / 60:.1f} min")


if __name__ == "__main__":
    main()
