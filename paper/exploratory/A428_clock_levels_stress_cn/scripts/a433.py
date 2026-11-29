"""A433: do cancer cells lose PER1 because they lose glucocorticoid responsiveness?
(registered in paper/docs/registered_experiments.md, A433; one scoring run.)

Per cohort / project and gene g over patients (pairs) i:   Delta_ig = a + b_IEG dIEG_i + sum_S b_S dS_i + e,
S in glucocorticoid-target score GC (FKBP5 TSC22D3 ZBTB16 KLF9 DUSP1), GC without DUSP1, Hallmark MYC targets V1, hypoxia, G2M
(clock genes removed), lineage retention (A410 programs), alone and jointly with GC. Scores = mean within-cohort (project) z of
log2 expression of the score genes; dS = target - reference. Pooled by REML + HKSJ (a427). Companions: 200 random 5-gene scores
(one gene per GC gene from the same expression decile; non-clock, non-IEG, non-GC) in place of GC, seed [433, 0].
Designs: D2 (A431: cancer cells vs adjacent-normal epithelium; primary), D1 (A431: vs normal epithelium of the same sample), TCGA
(A428 pairs with GISTIC).

    python -I a433.py [--smoke --out DIR]
--smoke: target / reference labels swapped at random within patient (pair); writes to --out only, nothing printed about estimates."""
import argparse
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a433")
args = ap.parse_args()
OUT = args.out
if args.smoke:
    assert OUT != HERE.parent / "output" / "a433", "--smoke needs --out DIR"
OUT.mkdir(parents=True, exist_ok=True)
sys.argv = ["a431", "--stage", "score", "--out", str(OUT)]
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a431 as C  # noqa: E402
from a431 import A, B, GENES, IEG, holm, canonical, say  # noqa: E402

GMT = C.DATA / "reference" / "h.all.v2024.1.Hs.symbols.gmt"
GC = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9", "DUSP1"]
LINEAGE = {"LUAD": "SFTPC SFTPB SFTPA1 SFTPA2 NAPSA LAMP3 SLC34A2 ABCA3",           # A410 `PROGRAMS` (copied)
           "THCA": "TG TPO TSHR PAX8 SLC26A4 DIO1 DIO2 FOXE1 NKX2-1 SLC5A5",
           "BRCA": "ESR1 PGR GATA3 FOXA1 XBP1 TFF1 AGR2 KRT18",
           "PRAD": "AR KLK3 KLK2 NKX3-1 TMPRSS2 FOLH1 ACP3",
           "COAD": "CDX1 CDX2 VIL1 KRT20 CEACAM5 CA2 SLC26A3 GUCA2A",
           "STAD": "MUC5AC TFF1 TFF2 GKN1 GKN2 PGC CLDN18 LIPF",
           "KIRC": "LRP2 CUBN SLC34A1 SLC22A6 SLC3A1 SLC5A12 ALDOB"}
LINEAGE = {c: [canonical(g) for g in v.split()] for c, v in LINEAGE.items()}
LIN_MAP = {"LUAD": "LUAD", "lung": "LUAD", "COAD": "COAD", "colorectal": "COAD", "STAD": "STAD", "gastric": "STAD", "PRAD": "PRAD",
           "prostate": "PRAD", "KIRC": "KIRC", "THCA": "THCA", "thyroid": "THCA", "BRCA": "BRCA", "breast": "BRCA"}
OUTGENES = ["PER1", "RORA", "ARNTL", "CLOCK", "CRY1", "NR1D2", "NR3C1"]
N_SETS = 200
CLOCK = set(GENES)
EXCL = CLOCK | set(IEG) | set(GC) | {"PER1"}


def hallmark():
    d = {}
    for line in open(GMT):
        f = line.rstrip("\n").split("\t")
        d[f[0]] = [g for g in f[2:] if g not in CLOCK]
    return {"MYC": d["HALLMARK_MYC_TARGETS_V1"], "HYPOXIA": d["HALLMARK_HYPOXIA"], "G2M": d["HALLMARK_G2M_CHECKPOINT"]}


HM = hallmark()
MODELS = {"GC": ["GC"], "GC_noDUSP1": ["GC_noDUSP1"], "MYC": ["MYC"], "HYPOXIA": ["HYPOXIA"], "G2M": ["G2M"], "LINEAGE": ["LINEAGE"],
          "GC+MYC": ["GC", "MYC"], "GC+HYPOXIA": ["GC", "HYPOXIA"], "GC+G2M": ["GC", "G2M"], "GC+LINEAGE": ["GC", "LINEAGE"],
          "GC+MYC+HYPOXIA+G2M": ["GC", "MYC", "HYPOXIA", "G2M"]}


# ---- data layer ----------------------------------------------------------------------------------------------------------------------
def units(smoke):
    rng = np.random.default_rng(1) if smoke else None
    for co in C.cohorts_d23() + C.cohorts_d1():
        if co["design"] not in ("D2", "D1"):
            continue
        P = C.prepare(co, rng)
        yield dict(design=co["design"], cohort=co["cohort"], cancer=co["cancer"], genes=P["genes"], T=P["T"], R=P["R"],
                   stat=np.vstack([P["T"], P["R"]]), mref=P["R"].mean(0))
        say(co["design"], co["cohort"])
    # TCGA pairs (A428 cache; pairs with GISTIC, as A428)
    sys.argv = ["a428", "--jobs", "4"]
    rngp = np.random.default_rng(433)
    Ps = {p: A.Proj(p, rngp) for p in A.PROJECTS}
    z = np.load(A.GCACHE / "gistic_subset.npz", allow_pickle=False)
    cnd = dict(zip(z["names"], z["cn"]))
    off = 0
    rs = np.random.default_rng(1)
    for p in A.PROJECTS:
        P = Ps[p]
        n_all = len(P.pt)
        keep = np.asarray(np.any([~np.isnan(cnd[g][off:off + n_all]) for g in ("PER1", "TP53", "ACTB", "MYC") if g in cnd], axis=0))
        off += n_all
        T, R = P.tum[P.pt][keep], P.nor[P.pn][keep]
        if smoke:
            s = rs.random(len(T)) < 0.5
            T, R = np.where(s[:, None], R, T), np.where(s[:, None], T, R)
        yield dict(design="TCGA", cohort=p, cancer=p, genes=P.genes, T=T, R=R, stat=np.vstack([P.tum, P.nor]), mref=P.mean_expr)
        say("TCGA", p)


def zmats(u):
    """z of every gene (statistics from u['stat']) for target and reference rows; zero-variance genes -> NaN."""
    mu, sd = u["stat"].mean(0), u["stat"].std(0)
    sd = np.where(sd > 0, sd, np.nan)
    return (u["T"] - mu) / sd, (u["R"] - mu) / sd


def score_genes(u, name):
    genes = u["genes"]
    if name == "GC":
        gl = GC
    elif name == "GC_noDUSP1":
        gl = [g for g in GC if g != "DUSP1"]
    elif name == "LINEAGE":
        c = LIN_MAP.get(u["cancer"])
        if c is None:
            return None
        gl = LINEAGE[c]
        if sum(g in genes for g in gl) < len(gl) / 2:
            return None
    elif name == "IEG":
        gl = IEG
    else:
        gl = HM[name]
    ix = [genes.get_loc(g) for g in gl if g in genes]
    return ix if ix else None


def dscore(zT, zR, ix):
    """target - reference of the mean z over the score genes (NaN-aware: genes without variance are skipped)."""
    return np.nanmean(zT[:, ix], axis=1) - np.nanmean(zR[:, ix], axis=1)


def ols(Y, X):
    n, k = X.shape
    if n - k < 1 or not (np.isfinite(X).all() and np.isfinite(Y).all()):
        return None
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ X.T @ Y
    r = Y - X @ b
    s2 = (r * r).sum(0) / (n - k)
    return b, np.sqrt(np.outer(np.diag(XtXi), s2))


def decile_pool(u):
    genes = u["genes"]
    bad = {genes.get_loc(g) for g in EXCL if g in genes}
    m = u["mref"]
    cand = np.array([i for i in np.flatnonzero(m > 0) if i not in bad])
    edges = np.quantile(m[cand], np.linspace(0, 1, 11)[1:-1])
    return cand, np.digitize(m[cand], edges), edges


# ---- per cohort ----------------------------------------------------------------------------------------------------------------------
def run_unit(u, nsets):
    n = u["T"].shape[0]
    genes = u["genes"]
    zT, zR = zmats(u)
    dieg = dscore(zT, zR, score_genes(u, "IEG"))
    dS = {}
    for nm in ("GC", "GC_noDUSP1", "MYC", "HYPOXIA", "G2M", "LINEAGE"):
        ix = score_genes(u, nm)
        if ix is not None:
            dS[nm] = dscore(zT, zR, ix)
    delta = u["T"] - u["R"]
    rows = []
    for g in OUTGENES:
        if g not in genes:
            continue
        y = delta[:, genes.get_loc(g)]
        f0 = ols(y[:, None], np.column_stack([np.ones(n), dieg]))
        if f0 is None:
            continue
        base = dict(design=u["design"], cohort=u["cohort"], cancer=u["cancer"], gene=g, n=n, delta_unadj=y.mean(),
                    se_delta_unadj=y.std(ddof=1) / np.sqrt(n), a_ieg=f0[0][0, 0], se_a_ieg=f0[1][0, 0], mean_dIEG=dieg.mean())
        rows.append(dict(base, model="IEG", term="IEG", b=f0[0][1, 0], se_b=f0[1][1, 0]))
        for mname, terms in MODELS.items():
            if not all(t in dS for t in terms):
                continue
            X = np.column_stack([np.ones(n), dieg] + [dS[t] for t in terms])
            f = ols(y[:, None], X)
            if f is None:
                continue
            for j, t in enumerate(terms):
                rows.append(dict(base, model=mname, term=t, b=f[0][2 + j, 0], se_b=f[1][2 + j, 0], a_adj=f[0][0, 0], se_a_adj=f[1][0, 0],
                                 dS_mean=dS[t].mean(), dS_se=dS[t].std(ddof=1) / np.sqrt(n)))
    # companions (PER1, GC-like 5-gene scores)
    comp = None
    if "GC" in dS and "PER1" in genes:
        y = delta[:, genes.get_loc("PER1")]
        cand, dec, edges = decile_pool(u)
        rng = np.random.default_rng([433, 0, zlib.crc32((u["design"] + u["cohort"]).encode())])
        gix = [genes.get_loc(g) for g in GC if g in genes]
        picks = []
        for gi in gix:
            pool = cand[dec == np.digitize(u["mref"][gi], edges)]
            picks.append(rng.choice(pool, nsets, replace=True))
        picks = np.array(picks).T                                    # nsets x 5
        cb, cse, cdm, cdse, ca, case = [], [], [], [], [], []
        for k in range(nsets):
            d = dscore(zT, zR, picks[k])
            f = ols(y[:, None], np.column_stack([np.ones(n), dieg, d]))
            if f is None:
                cb.append(np.nan); cse.append(np.nan); ca.append(np.nan); case.append(np.nan)
            else:
                cb.append(f[0][2, 0]); cse.append(f[1][2, 0]); ca.append(f[0][0, 0]); case.append(f[1][0, 0])
            cdm.append(d.mean()); cdse.append(d.std(ddof=1) / np.sqrt(n))
        comp = dict(b=np.array(cb), se_b=np.array(cse), dS=np.array(cdm), dS_se=np.array(cdse), a=np.array(ca), se_a=np.array(case))
    return rows, comp


def pool(est, se):
    return A.pool(est, se)


def main():
    nsets = 10 if args.smoke else N_SETS
    R_, COMP = [], {}
    for u in units(args.smoke):
        rows, comp = run_unit(u, nsets)
        R_ += rows
        if comp is not None:
            COMP[(u["design"], u["cohort"])] = comp
        del u
    pg = pd.DataFrame(R_)
    pg.to_csv(OUT / "per_gene_cohort.csv", index=False)

    def pooled_group(x):
        """pooled quantities of one design x gene x model x term group (rows per cohort)."""
        rb = pool(x.b, x.se_b)
        ri = pool(x.a_ieg, x.se_a_ieg)
        if rb is None or ri is None:
            return None
        out = dict(k_cohorts=rb["k"], n=int(x.n.sum()), a_ieg_only=ri["pooled"], a_ieg_only_ci_lo=ri["ci_lo"], a_ieg_only_ci_hi=ri["ci_hi"],
                   b=rb["pooled"], b_ci_lo=rb["ci_lo"], b_ci_hi=rb["ci_hi"], b_p_greater=A.one_sided_p(rb, +1), b_p_less=A.one_sided_p(rb, -1))
        if x.term.iloc[0] != "IEG":
            rd, ra = pool(x.dS_mean, x.dS_se), pool(x.a_adj, x.se_a_adj)
            if rd is None or ra is None:
                return None
            my = x.dS_mean.mean()
            out.update(dS=rd["pooled"], dS_ci_lo=rd["ci_lo"], dS_ci_hi=rd["ci_hi"], dS_p_less=A.one_sided_p(rd, -1), dS_mean_over_cohorts=my,
                       a_adj=ra["pooled"], a_adj_ci_lo=ra["ci_lo"], a_adj_ci_hi=ra["ci_hi"],
                       share=rb["pooled"] * my / ri["pooled"], tau_b=rb["tau"], I2_b=rb["I2"])
        return out

    out = []
    for (d, g, m, t), x in pg.groupby(["design", "gene", "model", "term"], sort=False):
        r = pooled_group(x)
        if r is not None:
            out.append(dict(design=d, gene=g, model=m, term=t, **r))
    allp = pd.DataFrame(out)
    # joint-model share total (sum over terms of the model)
    tot = allp[allp.term != "IEG"].groupby(["design", "gene", "model"]).share.sum().rename("share_model_total")
    allp = allp.merge(tot, on=["design", "gene", "model"], how="left")
    # companions of the PER1 / GC single-score model, pooled over the same cohorts
    cq = []
    for d in pg.design.unique():
        x = pg[(pg.design == d) & (pg.gene == "PER1") & (pg.model == "GC")]
        cohs = [c for c in x.cohort if (d, c) in COMP]
        ri = pool(x.a_ieg, x.se_a_ieg)
        rows_ = []
        for k in range(nsets):
            est = {q: np.array([COMP[(d, c)][q][k] for c in cohs]) for q in ("b", "se_b", "dS", "dS_se", "a", "se_a")}
            rb, rd, ra = pool(est["b"], est["se_b"]), pool(est["dS"], est["dS_se"]), pool(est["a"], est["se_a"])
            if rb is None or rd is None or ra is None:
                continue
            my = np.mean(est["dS"])
            rows_.append(dict(b=rb["pooled"], dS=rd["pooled"], a=ra["pooled"], share=rb["pooled"] * my / ri["pooled"]))
        c = pd.DataFrame(rows_)
        cq.append(dict(design=d, n_sets=len(c), **{f"comp_{q}_{s}": v for q in ("b", "dS", "a", "share") for s, v in
                                                     (("q05", c[q].quantile(.05)), ("median", c[q].median()), ("q95", c[q].quantile(.95)),
                                                      ("sd", c[q].std()))}))
        c.assign(design=d).to_csv(OUT / f"companions_{d}.csv", index=False)
    cq = pd.DataFrame(cq)
    per1 = allp[(allp.gene == "PER1") & (allp.term != "IEG")].merge(cq, on="design", how="left")
    gcm = (per1.model == "GC")
    per1.loc[~gcm, [c for c in per1 if c.startswith("comp_") or c == "n_sets"]] = np.nan
    per1.to_csv(OUT / "pooled.csv", index=False)

    # tests
    tests = []
    for fam, d, names in (("primary", "D2", ("H433.1", "H433.2")), ("secondary", "TCGA", ("H433.3a", "H433.3b"))):
        r = per1[(per1.design == d) & (per1.model == "GC")]
        if r.empty:
            continue
        r = r.iloc[0]
        p1, p2 = r.b_p_greater, r.dS_p_less
        ph = holm(pd.Series([p1, p2]))
        tests += [dict(hypothesis=names[0], family=fam, design=d, statement="b_GC > 0 and above companion q95", estimate=r.b, ci_lo=r.b_ci_lo,
                       ci_hi=r.b_ci_hi, p_one_sided=p1, p_holm=ph[0], companion_q95=r.comp_b_q95, companion_sd=r.comp_b_sd,
                       above_q95=bool(r.b > r.comp_b_q95), holds=bool(ph[0] < .05 and r.b > r.comp_b_q95), share=r.share),
                  dict(hypothesis=names[1], family=fam, design=d, statement="dGC < 0 and below companion q05", estimate=r.dS, ci_lo=r.dS_ci_lo,
                       ci_hi=r.dS_ci_hi, p_one_sided=p2, p_holm=ph[1], companion_q05=r.comp_dS_q05, companion_sd=r.comp_dS_sd,
                       below_q05=bool(r.dS < r.comp_dS_q05), holds=bool(ph[1] < .05 and r.dS < r.comp_dS_q05), share=r.share,
                       share_ge_half=bool(r.share >= .5), companion_share_q05=r.comp_share_q05, companion_share_q95=r.comp_share_q95)]
    pd.DataFrame(tests).to_csv(OUT / "tests.csv", index=False)

    ctr = allp[(allp.gene != "PER1") & (allp.gene != "NR3C1") & (allp.term != "IEG")]
    ctr = ctr[(ctr.gene == "RORA") | ((ctr.model == "GC") & ctr.gene.isin(["ARNTL", "CLOCK", "CRY1", "NR1D2"]))]
    ctr.to_csv(OUT / "controls.csv", index=False)
    nr = allp[(allp.gene == "NR3C1") & (allp.term == "IEG")].copy()
    u_ = []
    for d, x in pg[(pg.gene == "NR3C1") & (pg.model == "IEG")].groupby("design"):
        r = pool(x.delta_unadj, x.se_delta_unadj)
        u_.append(dict(design=d, delta_unadj=r["pooled"], delta_ci_lo=r["ci_lo"], delta_ci_hi=r["ci_hi"], delta_p_less=A.one_sided_p(r, -1)))
    nr.merge(pd.DataFrame(u_), on="design")[["design", "k_cohorts", "n", "delta_unadj", "delta_ci_lo", "delta_ci_hi", "delta_p_less", "a_ieg_only",
                                            "a_ieg_only_ci_lo", "a_ieg_only_ci_hi"]].to_csv(OUT / "nr3c1.csv", index=False)

    pc = []
    for (d, c, m, t), x in pg[(pg.gene == "PER1") & (pg.model.isin(["GC"])) & (pg.term == "GC")].groupby(["design", "cancer", "model", "term"]):
        r = pooled_group(x) if len(x) >= 2 else None
        if r is not None:
            pc.append(dict(design=d, cancer=c, pooled_by="REML+HKSJ", **r))
        elif len(x) == 1:
            q = x.iloc[0]
            pc.append(dict(design=d, cancer=c, pooled_by="single cohort", k_cohorts=1, n=q.n, a_ieg_only=q.a_ieg, b=q.b, dS=q.dS_mean,
                           a_adj=q.a_adj, share=q.b * q.dS_mean / q.a_ieg))
    pd.DataFrame(pc).to_csv(OUT / "per_cancer.csv", index=False)

    impl = [
        ("scores", "mean over the score genes of the within-cohort (D1, D2: z over target + reference rows of the cohort; TCGA: z over all tumours + normals "
                   "of the project, as A428's IEG score) z of log2 CPM (TCGA: A221 log2 CPM + 1); zero-variance genes skipped; dS = target - reference; "
                   "dIEG is the A428 / A221 IEG score built the same way"),
        ("hallmark", f"{GMT.name} (MSigDB 2024.1): HALLMARK_MYC_TARGETS_V1, HALLMARK_HYPOXIA, HALLMARK_G2M_CHECKPOINT with the 14 clock genes removed (PER1 is one of them); "
                     "overlap with the IEG set or GC genes (e.g. DUSP1, FOS, JUN in hypoxia) is NOT removed"),
        ("lineage", "A410 PROGRAMS (LUAD, THCA, BRCA, PRAD, COAD, STAD, KIRC), score as the other scores (A410 uses log2 CPM, within-cohort z); cohorts mapped by "
                    "cancer label: lung -> LUAD, colorectal -> COAD, gastric -> STAD, prostate -> PRAD, thyroid -> THCA, breast -> BRCA (D2 / D3 labels); D1 labels "
                    "LUAD COAD STAD PRAD; lung_mixed, kidney_unspecified and other cancers have no lineage score; TCGA projects BRCA COAD KIRC LUAD PRAD STAD THCA; "
                    "needs >= half of the program genes present. Lineage models are pooled over those cohorts only"),
        ("models", "Delta_PER1 = a + b_IEG dIEG + sum b_S dS, OLS per cohort / project (>= 4 patients, df >= 1), pooled REML + HKSJ; no copy-number term; "
                   "TCGA pairs = A428 pairs with a GISTIC column (as A428 / A430)"),
        ("share", "pooled b_S x mean over cohorts of the cohort mean dS / pooled intercept of the IEG-only model over the same cohorts; joint models: per term and "
                  "the model total (share_model_total)"),
        ("tests", "H433.1: one-sided HKSJ p (pooled b_GC > 0) and pooled b above companion q95 of b; H433.2: one-sided HKSJ p (pooled dGC < 0) and below companion q05 "
                  "of dS; holds = Holm p < 0.05 (2 tests of the family) and the companion condition; D2 = primary, TCGA = secondary, D1 descriptive"),
        ("companions", "200 sets per design; per cohort one random gene per GC gene from the same decile (deciles over non-clock, non-IEG, non-GC genes with reference mean > 0; "
                       "reference = reference compartment mean log2 CPM, TCGA: A221 mean expression); score = mean z of the 5 genes; same model on PER1; pooled per set over "
                       "cohorts by REML; seed [433, 0, crc32(design + cohort)]; companion share uses the real pooled IEG-only intercept"),
        ("controls", "RORA on every model; ARNTL, CLOCK, CRY1, NR1D2 on the single GC model; NR3C1: unadjusted and IEG-adjusted pooled difference only (nr3c1.csv)"),
        ("D2 / D1 cohorts", "A431 cohorts and rows (cache_a431, A423 split cache); cohorts with >= 4 patients"),
        ("smoke", str(args.smoke)),
    ]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done")


if __name__ == "__main__":
    main()
