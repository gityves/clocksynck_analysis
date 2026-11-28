"""A430: is the tumour PER1 / RORA deficit a damped tumour rhythm read at daytime sampling?
(registered in paper/docs/registered_experiments.md, A430; one scoring run.)

Delta_ig = m_g + beta_g * yhat_ig + b_IEG dIEG_i + b_CN CN_ig + e per TCGA project (A428 pairs, normalisation, covariates),
pooled by random effects (REML + HKSJ, A427). yhat_ig = predicted rhythmic deviation of gene g in the pair's normal sample:
the normal's clock state is projected from the 13 clock genes other than g (clocksync.paired projector, GTEx global waveform
with g dropped, unweighted array mode) after subtracting the GTEx mean of the matched tissue (same A221 log2 CPM pipeline),
then gene g's waveform row X_g is evaluated at that state (natural log -> log2 by 1/ln 2).

    python -I a430.py [--smoke] [--out DIR]

--smoke: expression (tumour, normal, GTEx) replaced by Gaussian noise; writes to --out only, prints no result."""
import argparse
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a430")
args = ap.parse_args()
OUT = args.out; OUT.mkdir(parents=True, exist_ok=True)
if args.smoke:
    assert OUT != HERE.parent / "output" / "a430", "--smoke needs --out DIR"
# reuse the A428 data layer (Proj, read_gistic, constants); its argparse reads sys.argv, so give it ours
sys.argv = ["a428", "--jobs", "4"] + (["--smoke", "--out", str(OUT / "_a428_smoke")] if args.smoke else [])
sys.path.insert(0, str(HERE))
import a428 as A  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync import deviation, paired  # noqa: E402
from a427 import holm, random_effects  # noqa: E402

GENES, PROJECTS, LN2 = A.GENES, A.PROJECTS, np.log(2.0)
WF = cs.gtex()                                   # global GTEx waveform (14 genes)
N_SPLIT = 30
say = A.say
PRIMARY = ["PER1", "RORA"]


def states_log2(Y, wf):
    """Clock-plane state (natural-log units) of rows of Y (log2 values minus a reference, columns in wf.genes order)."""
    x = pd.DataFrame(Y, columns=list(wf.genes))
    L = paired.projector(x, wf, counts=False)
    return paired.states(x, L, wf)[0]


def yhat_gene(Y13, wf13, wfg):
    """Predicted deviation of gene g (log2 units) at the state projected from the other genes."""
    return (states_log2(Y13, wf13) @ wfg.X.T).ravel() / LN2


def fit(y, dieg, cn, yh):
    """OLS of y on [1, yhat, dIEG, (CN)] (CN dropped as A428 when < MIN_MINOR pairs differ from the mode)."""
    n = len(y)
    use_cn = cn is not None and (cn != pd.Series(cn).mode().iloc[0]).sum() >= A.MIN_MINOR
    X = np.column_stack([np.ones(n), yh, dieg] + ([cn] if use_cn else []))
    k = X.shape[1]
    if n - k < 3:
        return None
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ y; r = y - X @ b
    se = np.sqrt(np.diag(XtXi) * (r @ r) / (n - k))
    return dict(m=b[0], se_m=se[0], beta=b[1], se_beta=se[1], b_ieg=b[2], se_ieg=se[2],
                b_cn=b[3] if use_cn else np.nan, se_cn=se[3] if use_cn else np.nan, cn_fitted=use_cn)


def fisher_pool(r, n):
    z, w = np.arctanh(np.clip(r, -0.999999, 0.999999)), np.asarray(n) - 3.0
    return float(np.tanh((z * w).sum() / w.sum()))


def sb(r):
    return 2 * r / (1 + r)


def main():
    rng = np.random.default_rng(430)
    sets = pd.read_csv(A.A221 / "random_sets.csv")
    need = set(GENES) | {a for g in GENES for a in A.ALIAS.get(g, [g])} | set(sets.gene)
    Ps = {p: A.Proj(p, rng) for p in PROJECTS}
    allsamp = [s for p in PROJECTS for s in Ps[p].sample]
    cnd = A.read_gistic(need, allsamp)
    rows, rel, san = [], [], []
    off = 0
    for p in PROJECTS:
        P = Ps[p]; n_all = len(P.pt)
        cnall = {g: v[off:off + n_all] for g, v in cnd.items()}; off += n_all
        keep = np.asarray(np.any([~np.isnan(cnall[g]) for g in cnall if g in ("PER1", "TP53", "ACTB", "MYC")], axis=0))
        gt = np.load(A.CACHE221 / f"{p}.npz", allow_pickle=False)["gtex"]
        gt = rng.normal(size=gt.shape) if args.smoke else gt.astype(np.float64)   # smoke: noise reference
        ref = gt.mean(0)
        nor = P.nor[P.pn]                                    # paired normals (all pairs), log2 CPM + 1
        names_clock = [P.genes[i] for i in P.clock]
        for j, g in enumerate(GENES):
            wfg = WF.subset([g]); wf13 = WF.drop(g)
            cols = [P.clock[GENES.index(h)] for h in wf13.genes]
            Y = nor[:, cols] - ref[cols]
            yh = yhat_gene(Y, wf13, wfg)
            # split-half reliability of the leave-gene-out state, projected onto g's waveform row
            rs = []
            for A_, B_ in deviation.split_genes(wf13, N_SPLIT, rng):
                ya = yhat_gene(nor[:, [P.clock[GENES.index(h)] for h in A_]] - ref[[P.clock[GENES.index(h)] for h in A_]], WF.subset(A_), wfg)
                yb = yhat_gene(nor[:, [P.clock[GENES.index(h)] for h in B_]] - ref[[P.clock[GENES.index(h)] for h in B_]], WF.subset(B_), wfg)
                rs.append(np.corrcoef(ya, yb)[0, 1])
            rel.append(dict(project=p, gene=g, n=len(yh), r_half=fisher_pool(np.array(rs), np.full(len(rs), len(yh))),
                            r_half_sd=float(np.std(rs))))
            obs = nor[:, P.clock[j]]
            san.append(dict(project=p, gene=g, n=len(yh), r=np.corrcoef(yh, obs - obs.mean())[0, 1]))
            cn = cnall.get(A.lookup(cnd, g) or "", None)
            f = fit(P.delta[keep][:, P.clock[j]], P.dieg[keep], None if cn is None else cn[keep], yh[keep])
            row = dict(project=p, gene=g, n=int(keep.sum()), mean_yhat=yh[keep].mean(), sd_yhat=yh[keep].std(ddof=1),
                       mean_dIEG=P.dieg[keep].mean())
            if f:
                row.update(f)
            rows.append(row)
        say(p, "done")
    pg = pd.DataFrame(rows); pg.to_csv(OUT / "per_gene_project.csv", index=False)
    rel = pd.DataFrame(rel)
    san = pd.DataFrame(san); san.to_csv(OUT / "sanity_yhat_vs_observed.csv", index=False)
    # reliability per gene (pooled over projects, Fisher z weighted by n) and Spearman-Brown
    rr = []
    for g, d in rel.groupby("gene", sort=False):
        r = fisher_pool(d.r_half.to_numpy(), d.n.to_numpy())
        rr.append(dict(gene=g, r_half=r, reliability_sb=sb(r), r_half_min_project=d.r_half.min(), r_half_max_project=d.r_half.max()))
    rr = pd.DataFrame(rr)
    pd.concat([rel.assign(reliability_sb=sb(rel.r_half)), rr.assign(project="pooled")], ignore_index=True).to_csv(OUT / "reliability.csv", index=False)

    a428 = pd.read_csv(A.HERE.parent / "output" / "pooled.csv").set_index("gene")
    out = []
    for g in GENES:
        d = pg[pg.gene == g]
        rm, rb = A.pool(d.m, d.se_m), A.pool(d.beta, d.se_beta)
        my = d.mean_yhat.mean(); R = rr.set_index("gene").loc[g, "reliability_sb"]
        a, delta = a428.loc[g, "a"], a428.loc[g, "delta_unadj"]
        share = rb["pooled"] * my; bc = rb["pooled"] / R
        mc = a - bc * my; tq = stats.t.ppf(0.975, rm["k"] - 1)
        out.append(dict(
            gene=g, k_projects=rm["k"], m=rm["pooled"], m_ci_lo=rm["ci_lo"], m_ci_hi=rm["ci_hi"], m_se_hksj=rm["se_hksj"],
            m_p_less_hksj=A.one_sided_p(rm, -1), beta=rb["pooled"], beta_ci_lo=rb["ci_lo"], beta_ci_hi=rb["ci_hi"],
            reliability_sb=R, beta_corrected=bc, mean_yhat=my, sd_yhat_within=d.sd_yhat.mean(),
            a428_adjusted=a, a428_delta_unadj=delta, sampling_share=share, share_frac_of_a428=share / a,
            share_frac_of_delta=share / delta, sampling_share_corrected=bc * my, share_frac_of_a428_corrected=bc * my / a,
            m_corrected=mc, m_corrected_ci_lo=mc - tq * rm["se_hksj"], m_corrected_ci_hi=mc + tq * rm["se_hksj"],
            m_corrected_p_less=float(stats.t.cdf(mc / rm["se_hksj"], rm["k"] - 1)),
            n_projects_beta_negative=int((d.beta < 0).sum())))
    pooled = pd.DataFrame(out); pooled.to_csv(OUT / "pooled.csv", index=False)

    t = pooled.set_index("gene").loc[PRIMARY].reset_index()
    t["p_holm"] = holm(t.m_p_less_hksj); t["p_holm_corrected"] = holm(t.m_corrected_p_less)
    t["ci_hi_below_0"] = t.m_ci_hi < 0; t["ci_hi_below_0_corrected"] = t.m_corrected_ci_hi < 0
    t["holds_registered"] = t.p_holm < 0.05
    t["holds_corrected"] = t.p_holm_corrected < 0.05
    t["holds_both"] = t.holds_registered & t.holds_corrected
    t["falls_share_ge_half"] = t.share_frac_of_a428.abs() >= 0.5
    t["falls_share_ge_half_corrected"] = t.share_frac_of_a428_corrected.abs() >= 0.5
    t.insert(0, "hypothesis", "H430.1")
    t[["hypothesis", "gene", "m", "m_ci_lo", "m_ci_hi", "m_p_less_hksj", "p_holm", "ci_hi_below_0", "holds_registered",
       "m_corrected", "m_corrected_ci_lo", "m_corrected_ci_hi", "m_corrected_p_less", "p_holm_corrected", "ci_hi_below_0_corrected",
       "holds_corrected", "holds_both", "share_frac_of_a428", "share_frac_of_a428_corrected", "falls_share_ge_half",
       "falls_share_ge_half_corrected"]].to_csv(OUT / "tests.csv", index=False)

    # descriptive across genes: signature vs A428 adjusted a; pooled beta vs A304 gain
    sig = pooled.beta * pooled.mean_yhat; sig_c = pooled.beta_corrected * pooled.mean_yhat
    desc = [dict(quantity="pearson_r(a428_adjusted, sampling_share) over 14 genes", value=np.corrcoef(pooled.a428_adjusted, sig)[0, 1]),
            dict(quantity="spearman_rho(a428_adjusted, sampling_share)", value=stats.spearmanr(pooled.a428_adjusted, sig)[0]),
            dict(quantity="pearson_r(a428_adjusted, sampling_share_corrected)", value=np.corrcoef(pooled.a428_adjusted, sig_c)[0, 1]),
            dict(quantity="spearman_rho(a428_adjusted, sampling_share_corrected)", value=stats.spearmanr(pooled.a428_adjusted, sig_c)[0]),
            dict(quantity="pearson_r(m, a428_adjusted)", value=np.corrcoef(pooled.m, pooled.a428_adjusted)[0, 1]),
            dict(quantity="mean beta over 14 genes (unweighted)", value=pooled.beta.mean()),
            dict(quantity="mean beta_corrected over 14 genes", value=pooled.beta_corrected.mean()),
            dict(quantity="mean reliability_sb", value=pooled.reliability_sb.mean())]
    z = pd.read_csv(A.HERE.parents[1] / "A304_cancer_gain_departure/output/a304r/tests.csv").set_index("readout")
    zc = pd.read_csv(A.HERE.parents[1] / "A304_cancer_gain_departure/output/a304r/core.csv")
    desc += [dict(quantity="A304r tumour/normal gain ratio, 14 genes (beta expected = ratio - 1)", value=z.loc["gain", "ratio"]),
             dict(quantity="A304r gain ratio, core loop", value=zc.ratio.iloc[0]),
             dict(quantity="beta expected from A304r 14-gene ratio (ratio - 1)", value=z.loc["gain", "ratio"] - 1),
             dict(quantity="beta expected from A304r core ratio (ratio - 1)", value=zc.ratio.iloc[0] - 1)]
    pd.DataFrame(desc).to_csv(OUT / "descriptive.csv", index=False)
    pooled[["gene", "m", "m_ci_lo", "m_ci_hi", "beta", "beta_corrected", "mean_yhat", "sampling_share", "share_frac_of_a428",
            "a428_adjusted"]].to_csv(OUT / "descriptive_genes.csv", index=False)

    impl = [
        ("waveform", "clocksync.gtex() global waveform (14 genes); leave-gene-out: waveform.drop(g), 13 genes"),
        ("projector", "clocksync.paired.projector(counts=False): unweighted WLS onto centred X, L 1 = 0; clocksync.paired.states with depth None "
                      "(log2 value x ln 2 = natural log, as for array data)"),
        ("data scale", "A221 log2(CPM + 1) of the paired normal; the +1 compresses low-expressed genes, as in A221/A428"),
        ("centring", "per gene, minus the mean of the matched-tissue GTEx samples (A221 cache, same log2 CPM pipeline), so the state is relative to the "
                     "GTEx tissue average; this fixes the origin of yhat (the offset changes m by beta x offset, not beta); sampling_share uses this origin"),
        ("yhat", "X_g (waveform row of g: amp cos psi, amp sin psi) . beta_state / ln 2 = log2 deviation of g at the 13-gene state; no per-project rescaling"),
        ("regression", "OLS per project on pairs with GISTIC: Delta ~ 1 + yhat + dIEG + CN (CN as A428, MIN_MINOR 3); pooled REML + HKSJ (a427)"),
        ("mean_yhat", "mean over projects of the project mean of yhat over the retained pairs"),
        ("sampling_share", "pooled beta x mean_yhat; fraction of the A428 pooled adjusted a (pooled.csv of A428) and of A428 delta_unadj"),
        ("reliability", f"{N_SPLIT} random balanced splits of the 13 genes into halves each spanning the plane (deviation.split_genes, cond <= 10); yhat_g from "
                        "each half; Pearson r across normals per project and split, Fisher z mean over splits, then n-3 weighted over projects; "
                        "Spearman-Brown 2r/(1+r) = reliability of the 13-gene state"),
        ("beta_corrected", "beta / reliability_sb, per gene"),
        ("m_corrected", "A428 pooled adjusted a - beta_corrected x mean_yhat; SE = HKSJ SE of the pooled m of the registered fit, t(k-1) interval"),
        ("decision", "holds_registered: Holm (2) adjusted one-sided HKSJ p (m < 0) < 0.05; holds_corrected likewise with m_corrected; holds_both = both; "
                     "ci_hi_below_0 columns give the unadjusted 95 % upper bound; falls if |share fraction of A428 a| >= 0.5"),
        ("sanity", "r(yhat_g, centred observed g) in the paired normals per project and gene (sanity_yhat_vs_observed.csv)"),
        ("smoke", str(args.smoke)),
    ]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done")


if __name__ == "__main__":
    main()
