"""A428: are the lower PER1 / PER3 / RORA levels in tumours a clock change, cis copy-number loss, or the stress programme?
(registered in paper/docs/registered_experiments.md, A428; one scoring run.)

Per TCGA project (the 13 A221 tumour / own-adjacent-normal projects) and clock gene g, over pairs i:
    Delta_ig = a_g + b_IEG,g * dIEG_i + b_CN,g * CN_ig + e,
Delta = log2 tumour - log2 normal (A221 normalisation, read from the A221 cache), dIEG = tumour - normal immediate-early
score (mean over FOS, FOSB, JUN, JUNB, EGR1-3, IER2, ATF3, NR4A1 of the within-project z of log2 expression), CN = GISTIC
thresholded copy number of the gene in the tumour (normal taken as diploid). Pooled over projects by random effects
(REML, HKSJ 95 %). Companions: the A221 decile-matched random genes (200 sets, each gene with its own CN), same model.

    python -I a428.py [--smoke] [--out DIR] [--jobs 4]

--smoke replaces the expression by Gaussian noise (pairs, IEG set, GISTIC unchanged), 10 sets, writes to --out only.
Only aggregates are written (no per-sample values)."""
import argparse
import gzip
import os
import sys
import time
import zlib
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
sys.path.insert(0, str(HERE.parents[1] / "A427_cancer_meta" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from a427 import holm, random_effects  # noqa: E402  (REML + HKSJ, Holm)
from clocksync.genes import gene_columns  # noqa: E402
import clocksync as cs  # noqa: E402
from common.paths import DATA  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--out", type=Path, default=HERE.parent / "output")
ap.add_argument("--jobs", type=int, default=4)
args = ap.parse_args()
args.jobs = min(args.jobs, 4)
if args.smoke:
    assert args.out != HERE.parent / "output", "--smoke needs --out DIR"
OUT = args.out; OUT.mkdir(parents=True, exist_ok=True)
A221 = HERE.parents[1] / "A221_tumour_normal_levels" / "output"
CACHE221 = DATA / "gtex_recount3" / "cache_a221"
XENA = DATA / "tcga" / "xena_gistic" / "Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz"
PURITY = DATA / "tcga_purity_absolute" / "mastercalls.txt"
GCACHE = DATA / "tcga" / "cache_a428"; GCACHE.mkdir(exist_ok=True)
SEED = zlib.crc32(b"A221")  # the random sets are A221's
GENES = list(cs.gtex().genes)
IEG = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "ATF3", "NR4A1"]
PROJECTS = ["BRCA", "COAD", "ESCA", "KICH", "KIRC", "KIRP", "LIHC", "LUAD", "LUSC", "PRAD", "STAD", "THCA", "UCEC"]
PRIMARY = ["PER1", "PER3", "RORA"]
ALIAS = {"CIART": ["CIART", "C1orf51"]}
MIN_MINOR = 3       # CN term fitted only if >= 3 pairs differ from the modal CN state
MIN_PROJ = 8        # pooled estimate of a random gene needs >= 8 projects
TOL = 1e-5
say = lambda *a: print(pd.Timestamp.now().strftime("%F %T"), *a, flush=True)
T0 = time.time()


# ---- data --------------------------------------------------------------------------------------------------------------------------
class Proj:
    """A221 cache of one project: log2 CPM tumours / normals (pairs), clock gene indices, IEG score."""

    def __init__(self, p, rng):
        z = np.load(CACHE221 / f"{p}.npz", allow_pickle=False)
        self.p, self.genes = p, pd.Index(z["genes"])
        self.tum, self.nor = z["tum"].astype(np.float64), z["nor"].astype(np.float64)
        if args.smoke:
            self.tum, self.nor = rng.normal(size=self.tum.shape), rng.normal(size=self.nor.shape)
        self.pt, self.pn = z["pair_t"], z["pair_n"]
        self.sample = np.array([s[:15] for s in z["tum_sample"]])[self.pt]   # tumour 15-char barcode of each pair
        self.full = np.array(z["tum_sample"])[self.pt]
        self.clock = np.array(gene_columns(list(self.genes), GENES))
        self.mean_expr = np.concatenate([z["tum"], z["nor"]]).mean(0)         # A221 definition (float32 data)
        both = np.concatenate([self.tum, self.nor])
        zs = (both - both.mean(0)) / both.std(0)                               # within-project z, tumours + normals
        ie = [self.genes.get_loc(g) for g in IEG]
        self.ieg = zs[:, ie].mean(1)
        self.dieg = self.ieg[:len(self.tum)][self.pt] - self.ieg[len(self.tum):][self.pn]
        self.delta = self.tum[self.pt] - self.nor[self.pn]                     # pairs x genes


def read_gistic(genes: set, samples: list) -> dict:
    """GISTIC thresholded state per gene (rows of `genes` found in the file) x `samples` (NaN where the sample is absent);
    text parse only, cached."""
    f = GCACHE / "gistic_subset.npz"
    key = zlib.crc32(("|".join(sorted(genes)) + "#" + "|".join(samples)).encode())
    if f.exists() and int(np.load(f)["key"]) == key:
        z = np.load(f, allow_pickle=False)
        return dict(zip(z["names"], z["cn"]))
    names, rows = [], []
    with gzip.open(XENA, "rt") as h:
        head = h.readline().rstrip("\n").split("\t")
        pos = {s: i for i, s in enumerate(head)}
        idx = np.array([pos.get(s, -1) for s in samples])
        have = idx >= 0
        for line in h:
            g = line[:line.index("\t")]
            if g in genes:
                v = line.rstrip("\n").split("\t")
                r = np.full(len(samples), np.nan, np.float32)
                r[have] = [float(v[i]) if v[i] != "" else np.nan for i in idx[have]]
                names.append(g); rows.append(r)
    np.savez_compressed(f, names=np.array(names), cn=np.array(rows), key=key)
    return dict(zip(names, rows))


def purity() -> pd.Series:
    return pd.read_csv(PURITY, sep="\t").set_index("array").purity


# ---- per-project regression ---------------------------------------------------------------------------------------------------------
def fit(y, dieg, cn, extra=None):
    """OLS of y on [1, dieg, (cn), (extra)]; the CN term is dropped when not estimable. Returns dict of a, b_ieg, b_cn and SEs.
    cn may be None (no GISTIC row for the gene)."""
    n = len(y)
    use_cn = False
    if cn is not None:
        c = cn[:n]
        mode = pd.Series(c).mode().iloc[0]
        use_cn = (c != mode).sum() >= MIN_MINOR
    cols = [np.ones(n), dieg] + ([cn] if use_cn else []) + ([extra] if extra is not None else [])
    X = np.column_stack(cols)
    k = X.shape[1]
    if n - k < 3:
        return None
    XtXi = np.linalg.pinv(X.T @ X)
    beta = XtXi @ X.T @ y
    r = y - X @ beta
    se = np.sqrt(np.diag(XtXi) * (r @ r) / (n - k))
    out = dict(a=beta[0], se_a=se[0], b_ieg=beta[1], se_ieg=se[1], b_cn=np.nan, se_cn=np.nan, cn_fitted=use_cn)
    if use_cn:
        out.update(b_cn=beta[2], se_cn=se[2])
    return out


def project_fits(P: Proj, cn_rows: dict, gene_idx: np.ndarray, names, keep):
    """Fit every gene in gene_idx on the pairs `keep` (boolean over the pairs: has GISTIC)."""
    d, di = P.delta[keep], P.dieg[keep]
    res = []
    for gi, nm in zip(gene_idx, names):
        cn = cn_rows.get(nm)
        r = fit(d[:, gi], di, None if cn is None else cn[keep])
        res.append(r)
    return res


def gistic_name(g):
    return next((a for a in ALIAS.get(g, [g])), g)


def lookup(cnd: dict, g):
    return next((a for a in ALIAS.get(g, [g]) if a in cnd), None)


# ---- pooling ------------------------------------------------------------------------------------------------------------------------
def pool(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float)
    m = np.isfinite(est) & np.isfinite(se) & (se > 0)
    if m.sum() < 2:
        return None
    return random_effects(est[m], se[m])


def one_sided_p(r, direction):
    """HKSJ one-sided p for H1 pooled < 0 (direction -1) or > 0 (+1)."""
    t = r["pooled"] / r["se_hksj"]
    return float(stats.t.cdf(t, r["k"] - 1) if direction < 0 else stats.t.sf(t, r["k"] - 1))


def slots(P: Proj, S_rows: pd.DataFrame):
    """Rank slot of each clock gene's decile-matched random gene (A221: ranks in blocks of ascending decile, block size = the
    number of clock genes in the decile; clock genes of one decile take the block in P.clock order)."""
    cand = np.setdiff1d(np.arange(len(P.genes)), P.clock)
    edges = np.quantile(P.mean_expr[cand], np.linspace(0, 1, 11)[1:-1])
    dec = np.digitize(P.mean_expr, edges)
    need = pd.Series(dec[P.clock]).value_counts().sort_index()
    start = dict(zip(need.index, np.concatenate([[0], np.cumsum(need.values)[:-1]])))
    seen, out = {}, []
    for j, i in enumerate(P.clock):
        d = dec[i]; out.append(start[d] + seen.get(d, 0)); seen[d] = seen.get(d, 0) + 1
    return np.array(out), dec


# ---- main -------------------------------------------------------------------------------------------------------------------------
def main():
    rng = np.random.default_rng(428)
    nsets = 10 if args.smoke else 200
    sets = pd.read_csv(A221 / "random_sets.csv")
    a221 = pd.read_csv(A221 / "per_gene_project.csv")
    pur = purity()
    Ps = {p: Proj(p, rng) for p in PROJECTS}
    need = set(GENES) | {a for g in GENES for a in ALIAS.get(g, [g])} | set(sets.gene)
    allsamp = [s for p in PROJECTS for s in Ps[p].sample]
    cnd = read_gistic(need, allsamp); say("gistic rows", len(cnd), "of", len(need))
    cov = []
    pg_rows, comp = [], {}
    off = 0
    for p in PROJECTS:
        P = Ps[p]; n_all = len(P.pt)
        cnall = {g: v[off:off + n_all] for g, v in cnd.items()}; off += n_all
        # a pair has GISTIC if its sample is in the Xena file (any gene row non-NaN); use PER1 / TP53 rows as the sentinel set
        any_cn = np.any([~np.isnan(cnall[g]) for g in cnall if g in ("PER1", "TP53", "ACTB", "MYC")], axis=0)
        keep = np.asarray(any_cn)
        pr = pur.reindex(P.sample).to_numpy()
        names_clock = [P.genes[i] for i in P.clock]
        present = [lookup(cnd, g) for g in GENES]
        cov.append(dict(project=p, pairs=n_all, pairs_with_gistic=int(keep.sum()), pairs_with_absolute_purity=int((keep & ~np.isnan(pr)).sum()),
                        clock_genes_with_gistic_row=sum(x is not None for x in present),
                        clock_genes_without_row=";".join(g for g, x in zip(GENES, present) if x is None),
                        mean_dIEG=P.dieg[keep].mean()))
        # --- A221 check: unadjusted per-project Delta on all pairs
        if not args.smoke:
            ref = a221[a221.project == p].set_index("gene").lfc_paired
            got = pd.Series(P.delta.mean(0)[P.clock], index=GENES)
            assert np.allclose(got.reindex(ref.index).to_numpy(), ref.to_numpy(), atol=TOL), f"A221 mismatch in {p}"
        # --- clock genes
        cn_for = {names_clock[j]: cnall.get(lookup(cnd, GENES[j]) or "", None) for j in range(len(GENES))}
        fits = project_fits(P, cn_for, P.clock, names_clock, keep)
        dk = P.delta[keep]
        for j, (g, f) in enumerate(zip(GENES, fits)):
            cn = cn_for[names_clock[j]]
            cnk = None if cn is None else cn[keep]
            row = dict(project=p, gene=g, n_pairs_all=n_all, n=int(keep.sum()), delta_all_pairs=P.delta[:, P.clock[j]].mean(),
                       delta_unadj=dk[:, P.clock[j]].mean(), se_delta_unadj=dk[:, P.clock[j]].std(ddof=1) / np.sqrt(keep.sum()),
                       se_delta_all_pairs=P.delta[:, P.clock[j]].std(ddof=1) / np.sqrt(n_all),
                       mean_dIEG=P.dieg[keep].mean(), mean_cn=np.nan if cnk is None else cnk.mean(),
                       n_cn_nonzero=-1 if cnk is None else int((cnk != 0).sum()), gistic_row=cn is not None)
            if f is not None:
                row.update(f)
                row["stress_share"] = f["b_ieg"] * row["mean_dIEG"]
                row["cn_share"] = f["b_cn"] * row["mean_cn"] if f["cn_fitted"] else 0.0
            pg_rows.append(row)
        # --- purity sensitivity: covariate x = 1 - ABSOLUTE purity of the tumour (a = pure-tumour difference)
        kp = keep & ~np.isnan(pr)
        d, di = P.delta[kp], P.dieg[kp]
        for j, g in enumerate(GENES):
            cn = cn_for[names_clock[j]]
            f = fit(d[:, P.clock[j]], di, None if cn is None else cn[kp], extra=1 - pr[kp])
            if f is not None:
                pg_rows.append(dict(project=p, gene=g, purity_model=True, n=int(kp.sum()), **f))
        # --- companions: every random gene, fitted once; clock gene g reads slot of its decile
        sl, dec = slots(P, None)
        gi = {g: i for i, g in enumerate(P.genes)}
        Sp = sets[(sets.project == p) & (sets.set < nsets)]
        S = np.array([[gi[g] for g in d_.sort_values("rank").gene] for _, d_ in Sp.groupby("set")])
        for j in range(len(GENES)):
            assert (dec[S[:, sl[j]]] == dec[P.clock[j]]).all()
        flat = S.ravel()
        fl = project_fits(P, cnall, flat, [P.genes[i] for i in flat], keep)
        comp[p] = (S, fl, sl)
        say(p, "done", f"{(time.time() - T0) / 60:.1f} min")
    cov = pd.DataFrame(cov); cov.to_csv(OUT / "coverage.csv", index=False)
    pg = pd.DataFrame(pg_rows)
    main_pg = pg[pg.get("purity_model").isna()].copy() if "purity_model" in pg else pg
    pur_pg = pg[pg.get("purity_model") == True].copy()  # noqa: E712
    main_pg.drop(columns=["purity_model"], errors="ignore").to_csv(OUT / "per_gene_project.csv", index=False)

    # ---- companions pooled per gene and set
    comp_rows = []
    for j, g in enumerate(GENES):
        for k in range(nsets):
            est = {q: [] for q in ("a", "b_cn", "b_ieg")}; sees = {q: [] for q in est}
            for p in PROJECTS:
                S, fl, sl = comp[p]
                f = fl[k * S.shape[1] + sl[j]]
                for q in est:
                    est[q].append(np.nan if f is None else f[q])
                    sees[q].append(np.nan if f is None else f[{"a": "se_a", "b_cn": "se_cn", "b_ieg": "se_ieg"}[q]])
            row = dict(gene=g, set=k)
            for q in est:
                m = np.isfinite(est[q]) & np.isfinite(sees[q])
                r = pool(np.array(est[q])[m], np.array(sees[q])[m]) if m.sum() >= MIN_PROJ else None
                row[q] = np.nan if r is None else r["pooled"]
            comp_rows.append(row)
    comp = pd.DataFrame(comp_rows); comp.to_csv(OUT / "companions_pooled.csv", index=False)

    # ---- pooled clock genes
    prow = []
    for g in GENES:
        d = main_pg[main_pg.gene == g]
        ra, rb, rc = pool(d.a, d.se_a), pool(d.b_ieg, d.se_ieg), pool(d.b_cn, d.se_cn)
        ru = pool(d.delta_unadj, d.se_delta_unadj); r0 = pool(d.delta_all_pairs, d.se_delta_all_pairs)
        ref = a221[a221.gene == g].lfc_paired
        c = comp[comp.gene == g]
        row = dict(gene=g, k_projects=ra["k"], a=ra["pooled"], a_ci_lo=ra["ci_lo"], a_ci_hi=ra["ci_hi"], a_se_hksj=ra["se_hksj"],
                   a_p_less_hksj=one_sided_p(ra, -1), tau=ra["tau"], I2=ra["I2"],
                   b_ieg=rb["pooled"], b_ieg_ci_lo=rb["ci_lo"], b_ieg_ci_hi=rb["ci_hi"],
                   k_cn=0 if rc is None else rc["k"], b_cn=np.nan if rc is None else rc["pooled"],
                   b_cn_ci_lo=np.nan if rc is None else rc["ci_lo"], b_cn_ci_hi=np.nan if rc is None else rc["ci_hi"],
                   b_cn_p_greater_hksj=np.nan if rc is None else one_sided_p(rc, +1),
                   delta_unadj=ru["pooled"], delta_unadj_ci_lo=ru["ci_lo"], delta_unadj_ci_hi=ru["ci_hi"],
                   delta_all_pairs_pooled=r0["pooled"], a221_mean_of_project_deltas=ref.mean(),
                   mean_dIEG_projects=main_pg[main_pg.gene == g].groupby("project").mean_dIEG.first().mean(),
                   mean_cn_projects=d.mean_cn.mean(),
                   stress_share=rb["pooled"] * d.mean_dIEG.mean(),
                   cn_share=np.nan if rc is None else rc["pooled"] * d.mean_cn.mean(),
                   stress_share_frac_of_delta=rb["pooled"] * d.mean_dIEG.mean() / ru["pooled"],
                   cn_share_frac_of_delta=np.nan if rc is None else rc["pooled"] * d.mean_cn.mean() / ru["pooled"],
                   comp_a_q05=c.a.quantile(0.05), comp_a_median=c.a.median(), comp_a_q95=c.a.quantile(0.95),
                   comp_b_cn_q05=c.b_cn.quantile(0.05), comp_b_cn_median=c.b_cn.median(), comp_b_cn_q95=c.b_cn.quantile(0.95),
                   comp_b_ieg_median=c.b_ieg.median(), n_comp=int(c.a.notna().sum()),
                   comp_p_a_le=(1 + (c.a <= ra["pooled"]).sum()) / (1 + c.a.notna().sum()),
                   n_a_negative=int((d.a < 0).sum()), n_a_positive=int((d.a > 0).sum()),
                   n_delta_negative=int((d.delta_unadj < 0).sum()), n_projects=len(d),
                   n_bcn_positive=int((d.b_cn > 0).sum()), n_bcn_fitted=int(d.b_cn.notna().sum()))
        prow.append(row)
    pooled = pd.DataFrame(prow); pooled.to_csv(OUT / "pooled.csv", index=False)
    # ---- tests
    t = pooled.set_index("gene")
    h1 = t.loc[PRIMARY].reset_index()[["gene", "a", "a_ci_lo", "a_ci_hi", "a_p_less_hksj", "comp_a_q05", "comp_a_median", "comp_p_a_le", "delta_unadj"]]
    h1["p_holm"] = holm(h1.a_p_less_hksj)
    h1["a_below_q05"] = h1.a < h1.comp_a_q05
    h1["ci_hi_below_0"] = h1.a_ci_hi < 0
    h1["holds"] = (h1.p_holm < 0.05) & h1.a_below_q05
    h1.insert(0, "hypothesis", "H428.1")
    h2 = t.loc[["PER1", "PER3"]].reset_index()[["gene", "b_cn", "b_cn_ci_lo", "b_cn_ci_hi", "b_cn_p_greater_hksj", "cn_share", "cn_share_frac_of_delta",
                                               "comp_b_cn_median", "comp_b_cn_q05", "comp_b_cn_q95"]]
    h2["p_holm"] = holm(h2.b_cn_p_greater_hksj)
    h2["holds"] = h2.b_cn_p_greater_hksj < 0.05
    h2.insert(0, "hypothesis", "H428.2")
    pd.concat([h1, h2], ignore_index=True).to_csv(OUT / "tests.csv", index=False)

    # ---- descriptive: normals-only PER1 vs IEG score; purity sensitivity
    nr = []
    for p in PROJECTS:
        P = Ps[p]; j = list(GENES).index("PER1")
        y = P.nor[P.pn][:, P.clock[j]]; x = P.ieg[len(P.tum):][P.pn]
        r = np.corrcoef(y, x)[0, 1]; z = np.arctanh(r); nn = len(y)
        nr.append(dict(project=p, n=nn, pearson_r=r, spearman_rho=stats.spearmanr(y, x)[0], fisher_z=z, se_z=1 / np.sqrt(nn - 3)))
    nr = pd.DataFrame(nr); rr = pool(nr.fisher_z, nr.se_z)
    nr = pd.concat([nr, pd.DataFrame([dict(project="pooled", n=nr.n.sum(), pearson_r=np.tanh(rr["pooled"]), fisher_z=rr["pooled"],
                                           se_z=rr["se_hksj"], ci_lo=np.tanh(rr["ci_lo"]), ci_hi=np.tanh(rr["ci_hi"]), tau=rr["tau"], I2=rr["I2"])])])
    nr.to_csv(OUT / "normals_per1_vs_ieg.csv", index=False)
    pr = []
    for g in GENES:
        d = pur_pg[pur_pg.gene == g]
        r = pool(d.a, d.se_a)
        pr.append(dict(gene=g, k=r["k"], a_purity_adj=r["pooled"], ci_lo=r["ci_lo"], ci_hi=r["ci_hi"],
                       a_registered=t.loc[g, "a"], n_pairs=int(d.n.sum())))
    pd.DataFrame(pr).to_csv(OUT / "purity_sensitivity.csv", index=False)
    impl = [
        ("IEG z-score", "per-gene z over all primary tumours + normals of the project in the A221 cache (not pairs only); score = mean over the 10 genes"),
        ("pairs without GISTIC", "a pair is dropped if its tumour barcode (15 char) has no Xena GISTIC column; delta_all_pairs checked against A221 before dropping"),
        ("CN term", f"fitted only if >= {MIN_MINOR} pairs differ from the modal CN state; otherwise dropped for that gene x project (b_CN NaN, CN share 0)"),
        ("missing GISTIC row", "gene with no row (e.g. unmapped symbol): fitted without CN term for clock genes; random genes likewise (CIART via C1orf51)"),
        ("OLS SE", "classical OLS SE, df = n - p; projects pooled with their SE by REML + HKSJ (a427.random_effects); b_CN pooled over projects where fitted"),
        ("companion", "A221 random_sets.csv, first 200 sets; clock gene g takes the random gene of its own decile slot in each project (clock genes of one decile "
         "take the block in P.clock order); pooled a, b_CN, b_IEG per gene per set by REML point estimate; min 8 projects"),
        ("companion q05", "5th percentile of the 200 pooled a (per gene); comp_p_a_le = (1 + #companion <= a)/(1 + n)"),
        ("H428.1 decision", "holds = Holm (3 genes) adjusted one-sided HKSJ p (H1: a < 0) < 0.05 AND a < companion q05; the unadjusted 95 % HKSJ upper bound is also given"),
        ("H428.2", "one-sided HKSJ p (H1: b_CN > 0) for PER1, PER3, Holm over the 2 given beside the raw p; holds on the raw p < 0.05"),
        ("shares", "stress share = pooled b_IEG x mean over projects of mean dIEG; CN share = pooled b_CN x mean over projects of mean CN (log2 units); "
         "fractions are relative to the pooled unadjusted Delta"),
        ("purity", "covariate 1 - ABSOLUTE purity of the tumour (normal taken pure), so a is the pure-tumour difference; pairs lacking purity dropped"),
        ("normals-only", "Pearson r of PER1 log2 vs IEG score among the paired normals, Fisher z pooled by REML + HKSJ, CI back-transformed"),
        ("unadjusted pooled Delta", "REML pooling of the retained-pair Delta (SE = sd/sqrt n); delta_all_pairs_pooled uses all pairs; A221's per-project values "
         "asserted equal (atol 1e-5) on all pairs; a221_mean_of_project_deltas is the unweighted mean of A221's values"),
        ("smoke", str(args.smoke)),
    ]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done", f"{(time.time() - T0) / 60:.1f} min")


if __name__ == "__main__":
    main()
