"""A427 inventory: copy every per-cancer / per-subtype estimate of the cancer arc into one long table.

Read-only assembly of EXISTING output files. No cross-cancer statistic is computed here (no pooled estimate, no Q / I2 /
tau, no correlation or regression across cancers). Per-cancer derived values are limited to ratios of two numbers of the
same cancer (gain high / low proliferation) that the atlas already prints.

    python build_inventory.py   ->  estimates.csv, coverage.csv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]            # paper/exploratory
PAPER = EXP.parent
A401 = EXP / "A401_cancer_timekeeping" / "output"
F5 = PAPER / "results/figure_5/output/cancer"

COLS = ["family", "amendment", "readout_name", "gene_set", "cancer", "subtype", "n", "n_cohorts", "estimate", "se", "lo90",
        "hi90", "ci_type", "companion_median", "companion_q05", "companion_q95", "z_vs_companion", "scale",
        "comparable_across_cancers", "source_file", "notes", "cancer_label_in_source"]
rows: list[dict] = []
MAP = {"breast": "BRCA", "colorectal": "CRC", "lung": "LUNG", "gastric": "STAD", "liver": "LIHC", "prostate": "PRAD",
       "esophageal": "ESCA", "ovarian": "OV", "cervical": "CESC", "head and neck": "HNSC", "thyroid": "THCA",
       "pancreatic": "PAAD", "skin": "SKCM", "kidney": "KIRC", "colon": "COAD", "uterus": "UCEC", "bladder": "BLCA"}


def rel(p):
    return str(Path(p).resolve().relative_to(PAPER.parent))


def g(x, default=np.nan):
    try:
        v = float(x)
        return v if np.isfinite(v) else default
    except (TypeError, ValueError):
        return default


def add(src, **kw):
    r = {c: np.nan for c in COLS}
    r.update(kw)
    r["source_file"] = rel(src)
    lab = r.get("cancer_label_in_source")
    if isinstance(lab, str) or pd.notna(lab):
        pass
    c = str(r["cancer"])
    if c in MAP:
        r["cancer_label_in_source"] = c
        r["cancer"] = MAP[c]
    rows.append(r)


def rd(p, **k):
    return pd.read_csv(p, **k)


# --------------------------------------------------------------------------------------------------------------------
# 1. Bulk paired TCGA: A138 pairing, A304 A3, A304 H304.1, A424, A175
# --------------------------------------------------------------------------------------------------------------------
def bulk_paired_tcga():
    d = EXP / "A138_cancer_estimability/output"
    pu = rd(d / "score/per_unit.csv").query("hypothesis == 'H138.4'").set_index("unit")
    rp = rd(d / "responsive/per_cancer.csv").set_index("cancer")
    a3 = rd(EXP / "A304_cancer_gain_departure/output/score/a3_per_cancer.csv").set_index("cancer")
    for c, x in pu.iterrows():
        r = rp.loc[c]
        add(d / "score/per_unit.csv", family="bulk_paired_TCGA", amendment="A138", readout_name="tumour_normal_pairing_corr",
            gene_set="14", cancer=c, n=x.n, n_cohorts="TCGA", estimate=x.statistic, lo90=g(a3.corr_lo.get(c)), hi90=g(a3.corr_hi.get(c)),
            ci_type="bootstrap 90 % (A304 A3 reproduction of the A138 statistic)" if c in a3.index else "none",
            companion_median=r.matched14_median, scale="corr (tumour vs own normal, 0-1)",
            comparable_across_cancers="partly: pairing depends on host spread and on n pairs; compare as excess over matched / responsive median, not raw",
            notes=f"label-permutation null mean {g(x.null_mean):.3f}, p {g(x.p):.4f}; gate p {g(x.gate_p):.4f}; responsive median {r.responsive_median:.3f}, "
                  f"responsive q95 {r.responsive_q95:.3f}; matched12 median {r.matched12_median:.3f}; per-free {r.per_free:.3f}; companion q05/q95 matched not per cancer on disk")
        add(d / "responsive/per_cancer.csv", family="bulk_paired_TCGA", amendment="A138 responsive", readout_name="tumour_normal_pairing_corr_vs_responsive",
            gene_set="14", cancer=c, n=r.n_pairs, n_cohorts="TCGA", estimate=r.registered, companion_median=r.responsive_median,
            companion_q95=r.responsive_q95, scale="corr", comparable_across_cancers="partly (see above)",
            notes="companion = narrow responsive (immediate-early) gene sets; matched14 median " + f"{r.matched14_median:.3f}")
    # purity / proliferation spread / pairing vs proliferation
    pc = rd(d / "h138_8/per_cancer.csv")
    for _, x in pc.iterrows():
        add(d / "h138_8/per_cancer.csv", family="bulk_paired_TCGA", amendment="A138 H138.8", readout_name="pairing_low_minus_high_purity_D",
            gene_set="14", cancer=x.cancer, n=x.n_pairs, estimate=x.D, scale="corr difference (low - high purity)",
            comparable_across_cancers="partly", notes=f"n with purity {x.n_with_purity}, median ABSOLUTE purity {x.median_purity}, "
            f"stat low {g(x.stat_low):.3f} (n {x.n_low}), stat high {g(x.stat_high):.3f} (n {x.n_high}); used_in_pool {x.used_in_pool}; no SE")
    # A304 A3
    for c, x in a3.iterrows():
        src = EXP / "A304_cancer_gain_departure/output/score/a3_per_cancer.csv"
        base = dict(family="bulk_paired_TCGA", amendment="A304 A3", cancer=c, n=x.n, n_cohorts="TCGA", gene_set="14",
                    ci_type="bootstrap 90 % (quantile 0.05 / 0.95)")
        add(src, readout_name="tumour_normal_corr", estimate=x["corr"], lo90=x.corr_lo, hi90=x.corr_hi, scale="corr",
            comparable_across_cancers="partly (spread dependent)", notes=f"GTEx tissue {x.tissue}, GTEx reliability rel {g(x.rel):.3f}", **base)
        add(src, readout_name="gain_G_tumour_on_normal", estimate=x.G, lo90=x.G_lo, hi90=x.G_hi, scale="gain (ratio of tumour to normal read amplitude)",
            comparable_across_cancers="yes, ratio scale (log ratio recommended); depends on normal reliability", notes="A304 gain G", **base)
        if pd.notna(x.c_T):
            add(src, readout_name="coupling_to_body_time_cT", estimate=x.c_T, lo90=x.c_T_lo, hi90=x.c_T_hi,
                scale="c (squared corr / GTEx reliability)", comparable_across_cancers="no: coupling scales with host spread; leans on GTEx reliability (descriptive, status C)",
                notes=f"GTEx tissue {x.tissue}, rel {g(x.rel):.3f}", **base)
            add(src, readout_name="gain_to_body_time", estimate=x.gain_body, lo90=x.gain_body_lo, hi90=x.gain_body_hi, scale="gain vs GTEx body-time axis",
                comparable_across_cancers="partly", notes=f"GTEx tissue {x.tissue}", **base)
    # A304 H304.1 high vs low proliferation
    p = rd(EXP / "A304_cancer_gain_departure/output/score/per_cancer.csv").query("contrast == 'H304.1'")
    src = EXP / "A304_cancer_gain_departure/output/score/per_cancer.csv"
    for _, x in p.iterrows():
        for nm, a, b, sc in [("gain_ratio_high_over_low_prolif", x.G_case, x.G_ref, "ratio of gains (case high prolif / ref low prolif)"),
                             ("departure_ratio_high_over_low_prolif", x.R_case, x.R_ref, "ratio of departure R")]:
            add(src, family="bulk_paired_TCGA", amendment="A304", readout_name=nm, gene_set="14", cancer=x.cancer, n=x.n,
                n_cohorts="TCGA", estimate=a / b if b > 0 else np.nan, scale=sc + "; derived per cancer from two copied values (use log ratio)",
                comparable_across_cancers="partly: ratio unstable when the low-proliferation gain is near 0 (BLCA, THCA, COAD); no SE on disk",
                notes=f"G/R case {a:.4f}, ref {b:.4f}; n high {x.n_case}, n low {x.n_ref}; pooled TCGA ratio 0.63 not replicated in CPTAC (A304r)")
    # A304r CPTAC
    cp = rd(EXP / "A304_cancer_gain_departure/output/a304r/per_type.csv")
    cap = {"LUAD": "LUAD", "CCRCC": "KIRC", "LSCC": "LUSC", "SKCM": "SKCM", "HNSCC": "HNSC", "PDAC": "PAAD", "UCEC": "UCEC", "STAD": "STAD"}
    src = EXP / "A304_cancer_gain_departure/output/a304r/per_type.csv"
    for _, x in cp.iterrows():
        for nm, a, b, sc in [("gain_ratio_high_over_low_prolif", x.G_high, x.G_low, "ratio of gains (high / low prolif)"),
                             ("departure_ratio_high_over_low_prolif", x.R_high, x.R_low, "ratio of departure R")]:
            add(src, family="bulk_paired_CPTAC", amendment="A304r", readout_name=nm, gene_set="14", cancer=cap[x.type], n=x.n, n_cohorts="CPTAC-3",
                estimate=a / b if b > 0 else np.nan, scale=sc + "; derived per type from two copied values",
                comparable_across_cancers="partly (no SE on disk)", notes=f"CPTAC type {x.type}; value high {a:.4f}, low {b:.4f}; n high {x.n_high}, n low {x.n_low}")
    # A424 per cancer slopes
    s = rd(EXP / "A304_cancer_gain_departure/output/a424/score/per_cancer.csv")
    cv = rd(EXP / "A304_cancer_gain_departure/output/a424/score/coverage.csv").set_index("cancer")
    co = rd(EXP / "A304_cancer_gain_departure/output/a424/score/corr.csv").set_index("cancer_" if False else "cancer")
    src = EXP / "A304_cancer_gain_departure/output/a424/score/per_cancer.csv"
    for _, x in s.iterrows():
        extra = f"r(prolif, ABSOLUTE purity) {g(co.r_prolif_purity.get(x.cancer)):.3f}; coverage ABSOLUTE {g(cv.coverage.get(x.cancer)):.2f}"
        add(src, family="bulk_paired_TCGA", amendment="A424", readout_name="per_pair_gain_slope_on_proliferation_adj_purity", gene_set="14",
            cancer=x.cancer, n=x.n, n_cohorts="TCGA", estimate=x.slope_prolif, se=x.se_prolif, lo90=x.slope_prolif - 1.645 * x.se_prolif,
            hi90=x.slope_prolif + 1.645 * x.se_prolif, ci_type="model SE; 90 % = est +- 1.645 SE (normal approx., derived per cancer)",
            scale="slope per SD of proliferation (G2M) on per-pair gain, purity-adjusted", comparable_across_cancers="yes (SD units); pooled slope -0.083 is not clock-specific (21.5th matched pct)",
            notes=extra + f"; purity slope {x.slope_purity:.3f} (se {x.se_purity:.3f})")
        add(src, family="bulk_paired_TCGA", amendment="A424", readout_name="per_pair_gain_slope_on_proliferation_unadjusted", gene_set="14",
            cancer=x.cancer, n=x.n, n_cohorts="TCGA", estimate=x.slope_prolif_unadj, se=x.se_prolif_unadj, ci_type="model SE", scale="slope per SD",
            comparable_across_cancers="yes (SD units)", notes=extra)
    # A175 pairing by proliferation tertile
    s = rd(EXP / "A175_c1_pairing_strata/output/per_cancer.csv")
    for _, x in s.iterrows():
        add(EXP / "A175_c1_pairing_strata/output/per_cancer.csv", family="bulk_paired_TCGA", amendment="A175", readout_name="pairing_low_minus_high_proliferation_D",
            gene_set="14", cancer=x.cancer, n=x.n_pairs, n_cohorts="TCGA", estimate=x.D_low_minus_high, scale="corr difference (low - high proliferation tertile)",
            comparable_across_cancers="partly: pooled D +0.158 is clock-specific in TCGA; per cancer tertiles of 6-38 pairs, no SE on disk",
            notes=f"tertile n {x.n_low}/{x.n_mid}/{x.n_high}; stat low {x.stat_low:.3f}, mid {x.stat_mid:.3f}, high {x.stat_high:.3f}; spearman(G2M, purity) {x.spearman_g2m_vs_purity:.3f}; in_pool {x.in_pool}")
    # A186 CPTAC pairing
    cptac = rd(EXP / "A186_cptac_c1/output/per_type.csv")
    for _, x in cptac.iterrows():
        add(EXP / "A186_cptac_c1/output/per_type.csv", family="bulk_paired_CPTAC", amendment="A186", readout_name="pairing_low_minus_high_proliferation_D",
            gene_set="14", cancer=cap.get(x.type, x.type), n=x.n_pairs, n_cohorts="CPTAC-3", estimate=x.D_low_minus_high, scale="corr difference",
            comparable_across_cancers="partly (no SE)", notes=f"CPTAC type {x.type}; stat low {x.stat_low:.3f}, high {x.stat_high:.3f}; n low {x.n_low}, high {x.n_high}; in_pool {x.in_pool}")
        add(EXP / "A186_cptac_c1/output/per_type.csv", family="bulk_paired_CPTAC", amendment="A186", readout_name="pairing_tertile_mid",
            gene_set="14", cancer=cap.get(x.type, x.type), n=x.n_pairs, n_cohorts="CPTAC-3", estimate=x.stat_mid, scale="corr (mid proliferation tertile)",
            comparable_across_cancers="partly", notes="CPTAC pairing at mid tertile")
    # A221 clock-gene level changes
    pg = rd(EXP / "A221_tumour_normal_levels/output/per_gene_project.csv")
    el = rd(EXP / "A221_tumour_normal_levels/output/eligibility.csv").set_index("project")
    for _, x in pg.iterrows():
        add(EXP / "A221_tumour_normal_levels/output/per_gene_project.csv", family="bulk_paired_TCGA", amendment="A221", readout_name=f"clock_gene_level_lfc_{x.gene}",
            gene_set=f"14 ({x.gene})", cancer=x.project, n=g(el.pairs.get(x.project)), n_cohorts="TCGA", estimate=x.lfc_paired,
            scale="log2 fold change tumour vs paired normal", comparable_across_cancers="yes (log2 fold change); GTEx-as-normal column exaggerates (design_diff)",
            notes=f"lfc vs GTEx {x.lfc_gtex:.3f}; design diff {x.design_diff:.3f}; no SE per gene on disk; level, not rhythm")
    ie = rd(EXP / "A221_tumour_normal_levels/output/immediate_early.csv")
    for _, x in ie.iterrows():
        add(EXP / "A221_tumour_normal_levels/output/immediate_early.csv", family="bulk_paired_TCGA", amendment="A221", readout_name="immediate_early_genes_mean_lfc",
            gene_set="10 IEG", cancer=x.project, n=g(el.pairs.get(x.project)), n_cohorts="TCGA", estimate=x.lfc_paired,
            scale="log2 fold change (mean of 10 immediate-early genes)", comparable_across_cancers="yes", notes=f"vs GTEx {x.lfc_gtex:.3f}; companion class for clock-gene level change")
    sd = rd(EXP / "A221_tumour_normal_levels/output/share_down.csv")
    for _, x in sd.iterrows():
        add(EXP / "A221_tumour_normal_levels/output/share_down.csv", family="bulk_paired_TCGA", amendment="A221", readout_name="share_of_clock_genes_down_in_tumour",
            gene_set="14", cancer=x.project, n=g(el.pairs.get(x.project)), n_cohorts="TCGA", estimate=x.clock_down_paired,
            companion_median=x.random_down_paired, scale="share of 14 genes with lower level", comparable_across_cancers="yes (share)",
            notes=f"random gene sets mean share down {x.random_down_paired:.3f}; GTEx-design share {x.clock_down_gtex:.3f}")
    # A52 / A97 / A87 per cancer (archive, TCGA paired)
    a87 = rd(F5 / "a87_tcga.csv").rename(columns={"Unnamed: 0": "q"})
    for _, x in a87.iterrows():
        add(F5 / "a87_tcga.csv", family="bulk_paired_TCGA", amendment="A87", readout_name=f"A87_{x.q}", gene_set="14", cancer=x.cancer,
            n=x.n, n_cohorts="TCGA", estimate=x.estimate, lo90=np.nan, hi90=np.nan, scale="A87 quantity (d_* = tumour minus normal difference; case / ref = tumour / normal level; align_corr = alignment)",
            comparable_across_cancers="partly", notes=f"interval lo {x.lo:.3f} hi {x.hi:.3f} (level not stated in file; archive A87 script); doc: see compute_decomposition.py")
        rows[-1]["ci_type"] = "interval in file, level not stated (lo/hi in notes)"
    a83p = rd(F5 / "a83_paired.csv")
    for _, x in a83p.iterrows():
        add(F5 / "a83_paired.csv", family="bulk_paired_TCGA", amendment="A83", readout_name="clock_plane_share_paired_tumour_minus_normal", gene_set="14",
            cancer=x.cancer, n=x.n, n_cohorts="TCGA", estimate=x["diff"], scale="difference of clock-shaped share (tumour - normal)",
            comparable_across_cancers="yes (share difference)", notes=f"tumour share {x.share_tumour:.3f} (p {x.p_tumour:.3f}); normal share {x.share_normal:.3f} (p {x.p_normal:.3f}); p two-sided {x.p_two:.4f}")


# --------------------------------------------------------------------------------------------------------------------
# 2. Bulk tumour-only
# --------------------------------------------------------------------------------------------------------------------
def bulk_tumour_only():
    a = rd(F5 / "a83_all_tumours.csv")
    for _, x in a.iterrows():
        add(F5 / "a83_all_tumours.csv", family="bulk_tumour_only", amendment="A83", readout_name="clock_shaped_share_all_tumours", gene_set="14", cancer=x.project,
            n=x.tumours, n_cohorts="TCGA", estimate=x.share, companion_median=x.share_null,
            scale="share of centred log fractions in the clock plane (0-1)", comparable_across_cancers="yes (share vs its own permuted-acrophase null); depends on n tumours",
            notes=f"p vs permuted-acrophase planes {x.p:.4f}; companion_median is the null mean of the share; no SE")
    d = EXP / "A171_luad_lihc/output/tcga_all.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_tumour_only", amendment="A171", readout_name="coherence_high_minus_low_proliferation_T", gene_set="14", cancer=x.project,
            n=x.n, n_cohorts="TCGA", estimate=x["T"], companion_median=x.null_mean,
            scale="coherence difference (high - low proliferation), stratified permutation null", comparable_across_cancers="yes (same statistic); power differs",
            notes=f"null sd {x.null_sd:.3f}, MDE 80 % {x.MDE_80pct:.3f}, p one-lower {x.p_one_lower:.4f}; no SE of T on disk (null SD is the precision proxy)")
    d = EXP / "A172_tcga_unseen/output/per_project.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_tumour_only", amendment="A172", readout_name="coherence_high_minus_low_proliferation_T", gene_set="14", cancer=x.project,
            n_cohorts="TCGA", estimate=x["T"], companion_median=x.null_mean, companion_q05=x.pseudo_q05,
            scale="coherence difference (high - low proliferation)", comparable_across_cancers="yes (same statistic); unseen projects, MDE 0.17-0.37",
            notes=f"null sd {x.null_sd:.3f}, MDE {x.MDE_80pct:.3f}; pseudo-clock percentile {x.pseudo_percentile}; T without PER1/NR1D1 {x.T_noPER1NR1D1:.3f}; verdict {x.verdict}; n per project in eligibility.csv")
    el = rd(EXP / "A172_tcga_unseen/output/eligibility.csv").set_index("project")
    for r in rows[-12:]:
        r["n"] = g(el.n_primary_patients.get(r["cancer"]))
    d = F5 / "a97_proliferation_per_cancer.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_tumour_only", amendment="A97", readout_name="coherence_slope_on_proliferation", gene_set="14", cancer=x.cancer, n=x.n, n_cohorts="TCGA",
            estimate=x.d_coh_prolif, scale="coherence change per proliferation (archive A97)", comparable_across_cancers="partly",
            notes=f"purity slope {x.d_coh_purity:.3f}; spearman(prolif, purity) {x.spearman_prolif_purity:.3f}; note A424 erratum: A127 'purity' is an infiltrate score; no SE")
    d = F5 / "a97_survival_per_cancer.csv"
    for _, x in rd(d).iterrows():
        add(d, family="prognosis", amendment="A97", readout_name=f"survival_logHR_{x.score}", gene_set="14", cancer=x.cancer, n=x.n, n_cohorts="TCGA",
            estimate=x.logHR, se=x.se, lo90=np.nan, hi90=np.nan, ci_type="Wald 95 % in file (lo/hi are HR, 95 %)", scale="log hazard ratio per unit score",
            comparable_across_cancers="yes (log HR; units of the score differ little)", notes=f"events {x.events}, HR {x.HR:.3f} (95 % {x.lo:.3f}-{x.hi:.3f}), p {x.p:.3f}, stage used {x.stage_used}")
    # per-project descriptives with n cells (A213, A215, A217, A219)
    for fol, amd, lab in [("A213_heterogeneity_coherence", "A213", "descr"), ("A215_checkpoint_coherence", "A215", "descr"), ("A217_subtype_matched", "A217", "descr")]:
        d = EXP / fol / "output/descriptive_per_project.csv"
        t = rd(d)
        tests = rd(EXP / fol / "output/tests.csv")
        mname = dict(zip(tests.hypothesis, tests.get('measure', tests.get('cohort', ''))))
        for _, x in t.iterrows():
            proj = x.get("project", x.get("stratum"))
            add(d, family="bulk_tumour_only", amendment=amd, readout_name=f"{x.hypothesis}_within_project_T", gene_set="14", cancer=proj, n=np.nan, n_cohorts="TCGA",
                estimate=x["T"], scale="coherence contrast within project (see tests.csv for the contrast definition)",
                comparable_across_cancers="partly: strata per project small (n_cells 1-9), contrasts defined per hypothesis", notes=f"contrast: {mname.get(x.hypothesis, '')}; n matched cells {x.n_cells}; hypothesis {x.hypothesis}; descriptive, no SE or null per project")
    for fol, amd in [("A219_subtype_coherence", "A219")]:
        d = EXP / fol / "output/descriptive_per_group.csv"
        for _, x in rd(d).iterrows():
            proj = x.cohort
            add(d, family="bulk_subtype", amendment=amd, readout_name=f"{x.hypothesis}_coherence_per_subtype", gene_set="14", cancer=proj,
                subtype=x.group, n=x.n, n_cohorts=1, estimate=x.coherence_w, scale="clock-shaped coherence (weighted), 0-1",
                comparable_across_cancers="partly: proliferation and purity differ by subtype; contrasts matched in A217/A219", notes=f"n strata cells {x.n_cells}; descriptive, no SE")
    d = EXP / "A127_scanb/output/a127_coherence_per_pam50.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_subtype", amendment="A127", readout_name="coherence_per_PAM50", gene_set="14", cancer="BRCA (SCAN-B)", subtype=x.pam50, n=x.n,
            n_cohorts=1, estimate=x.coherence, lo90=np.nan, hi90=np.nan, ci_type="interval in file (level not stated; lo/hi in notes)", scale="coherence 0-1",
            comparable_across_cancers="partly (subtype confounded with proliferation)", notes=f"lo {x.lo:.3f}, hi {x.hi:.3f}")
    # A171 / A173 per cohort tests (tumour-only coherence, lung / liver / gastric)
    for fol, amd, key in [("A171_luad_lihc", "A171", "series"), ("A173_gastric_lung_histology", "A173", "series")]:
        d = EXP / fol / "output/tests.csv"
        for _, x in rd(d).iterrows():
            T = x.get("T", x.get("stat"))
            cancer = {"H171.1": "LUAD", "H171.2": "LUAD", "H171.3": "LIHC", "H171.4": "LIHC", "H173.1": "STAD", "H173.2": "STAD", "H173.3": "STAD", "H173.4": "LUAD/LUSC/ADC"}.get(x.hypothesis, "")
            add(d, family="bulk_tumour_only", amendment=amd, readout_name=f"{x.hypothesis}_coherence_high_minus_low_proliferation_or_histology", gene_set=f"{x.get('n_genes', 14)}",
                cancer=cancer, n=x.n_tumours, n_cohorts=1, estimate=T, companion_median=x.get("null_mean", np.nan), companion_q05=x.pseudo_q05,
                scale="coherence difference T", comparable_across_cancers="yes (statistic); one external cohort per row",
                notes=f"series {x[key]}; null sd {x.null_sd:.3f}, MDE {x.MDE_80pct:.3f}; pseudo-clock percentile {x.pseudo_percentile}; verdict {x.verdict}")
    d = EXP / "A166_metabric/output/a166_tests.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_subtype", amendment="A166", readout_name=f"{x.hypothesis}_ER_minus_vs_plus_coherence", gene_set="14", cancer="BRCA (METABRIC)", subtype="ER- vs ER+",
            n=x.n_tumours, n_cohorts=1, estimate=x["T"], companion_median=x.pseudo_median, companion_q05=x.pseudo_q05, scale="coherence difference ER- minus ER+",
            comparable_across_cancers="no (breast only)", notes=f"null sd {x.null_sd:.3f}, MDE {x.MDE_80pct:.3f}; SCAN-B effect {x.scanb_effect}; pseudo percentile {x.pseudo_percentile}")
    d = EXP / "A127_scanb/output/a127_tests.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_subtype", amendment="A127", readout_name=x.test, gene_set="14", cancer="BRCA (SCAN-B)", n=x.n_tumours, n_cohorts=1, estimate=x["T"],
            companion_median=x.null_mean, companion_q05=x.null_q05, scale="coherence difference", comparable_across_cancers="no (breast only)",
            notes=f"null sd {x.null_sd:.3f}, MDE {x.MDE_80pct:.3f}, strata {x.n_strata}")
    d = EXP / "A220_signature_benchmark/output/per_cohort.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_tumour_only", amendment="A220", readout_name="clock14_coherence_c_in_signature_benchmark", gene_set="14", cancer=x.cohort, n=x.n, n_cohorts=1,
            estimate=x.clock14_c, scale="clock-14 coherence c (benchmark cohort)", comparable_across_cancers="partly", notes=f"events {x.events}; incoherence {x.clock14_inc:.4f}; percentile of random sets {x.clock14_pct_c}; validated signatures {x.clock_validated}")
    d = EXP / "A224_cis_copy_number/output/tests.csv"  # BRCA only
    # subtype n counts from the TCGA subtype file (counts only)
    s = rd(EXP / "A217_subtype_matched/output/subtypes_tcga.csv")
    for (p, st), k in s.groupby(["project", "subtype"]).size().items():
        if st != p:
            add(EXP / "A217_subtype_matched/output/subtypes_tcga.csv", family="subtype_counts", amendment="A217", readout_name="TCGA_subtype_count", gene_set="n/a", cancer=p, subtype=st,
                n=k, n_cohorts="TCGA", estimate=np.nan, scale="count of tumours with the subtype label", comparable_across_cancers="n/a")


# --------------------------------------------------------------------------------------------------------------------
# 3. Single cell
# --------------------------------------------------------------------------------------------------------------------
def single_cell():
    f = A401 / "score/per_cancer.csv"
    t = rd(f)
    t["readout"] = t.readout.astype(str)
    for _, x in t.iterrows():
        if x.status != "ok":
            continue
        gs = "14" if x.readout == "14" else "core"
        base = dict(family="single_cell_cancer_cells", amendment="A401", gene_set=gs, cancer=x.cancer, n=x.patients, n_cohorts=x.cohorts)
        add(f, readout_name="cancer_cell_coupling_c_mal", estimate=x.c_mal, lo90=x.c_lo90, hi90=x.c_hi90, ci_type="bootstrap 90 %",
            companion_median=x.matched_median, companion_q95=x.matched_q95, z_vs_companion=x.z_mal,
            scale="coupling c of cancer cells to tumour-stroma host (0-1)", comparable_across_cancers="partly: coupling scales with host spread; use z vs matched (per cancer) or z2/psi",
            notes=f"matched mean {x.matched_mean:.3f}, sd {x.matched_sd:.3f}, share matched >= obs {x.share_matched_ge}; p_c {x.p_c:.4f}; boundary {x.boundary_type}; host reliability {g(x.host_reliability):.3f}; "
                  f"patients with malignant {g(x.n_mal)}; P401 pass {x.p401_pass}", **base)
        add(f, readout_name="cancer_cell_amplitude_ratio_to_fibroblast", estimate=x.A_mal, lo90=x.A_mal_lo, hi90=x.A_mal_hi, ci_type="bootstrap 90 %",
            scale="amplitude of cancer cells relative to tumour fibroblasts (ratio; log ratio recommended)", comparable_across_cancers="yes (ratio of read amplitudes on the same host)",
            notes=f"amplitude reference {x.amplitude_reference}", **base)
        add(f, readout_name="cancer_cell_offset_h", estimate=x.offset_mal_h, lo90=x.offset_mal_lo, hi90=x.offset_mal_hi, ci_type="bootstrap 90 %",
            scale="hours (phase offset of cancer cells vs host)", comparable_across_cancers="phase: only on a common axis with common-axis companions (see METHOD pair-phase rule)", **base)
        add(f, readout_name="stroma_P401_z", estimate=x.P, scale="P401 stroma score (strength of the stromal host, no interval on disk)", comparable_across_cancers="partly",
            notes=f"fibroblast-chain coupling {g(x.c_str_chain):.3f}; c_str fibroblast {g(x.c_str_fibroblast):.3f}, endothelial {g(x.c_str_endothelial):.3f}, mural {g(x.c_str_mural):.3f} (no interval)", **base)
        add(f, readout_name="bulk_pairing_A138_copy", estimate=x.bulk_pairing, scale="corr (copy of A138)", comparable_across_cancers="partly",
            notes=f"A83 share {g(x.a83_share):.3f}; TCGA project {x.tcga}; tcga matched flag {x.matched}", **base)
    # A423
    p = A401 / "a423/score"
    for fn, nm in [("per_cancer.csv", "cancer_cell_label_audit")]:
        t = rd(p / fn)
        for _, x in t.iterrows():
            add(p / fn, family="single_cell_cancer_cells", amendment="A423", readout_name=f"{nm}_{x.target}", gene_set="14" if str(x.readout) == "14" else "core", cancer=x.cancer, n=x.patients,
                estimate=x.coupling, lo90=x.c_lo90, hi90=x.c_hi90, ci_type="bootstrap 90 %", companion_median=x.matched_median, companion_q95=x.matched_q95, z_vs_companion=x.z,
                scale="coupling c to tumour-stroma host", comparable_across_cancers="partly (spread dependent; z vs matched is the comparable scale)",
                notes=f"target {x.target}; matched mean {x.matched_mean:.3f}, sd {x.matched_sd:.3f}; median UMI high {x.median_umi_high}, low {x.median_umi_low}")
    t = rd(p / "d423_3_per_cancer.csv")
    for _, x in t.iterrows():
        for h in ["all", "high", "low"]:
            add(p / "d423_3_per_cancer.csv", family="single_cell_cancer_cells", amendment="A423", readout_name=f"epithelial_coupling_by_UMI_{h}", gene_set="14" if str(x.readout) == "14" else "core",
                cancer=x.cancer, n=x[f"patients_epi_{h}"], estimate=x[f"coupling_epi_{h}"], z_vs_companion=x[f"z_epi_{h}"], scale="coupling c (epithelial cells, UMI strata)",
                comparable_across_cancers="partly", notes="no interval in file")
    # A388
    d = EXP / "A388_malignant_tumour_host/output/score/d388_1.csv"
    for _, x in rd(d).iterrows():
        sub = "LUAD/mixed" if x.scheme == "B" else ""
        add(d, family="single_cell_cancer_cells", amendment="A388", readout_name=f"malignant_coupling_scheme_{x.scheme}", gene_set="14" if str(x.readout) == "14" else "core", cancer=x.cancer,
            n=x.n, estimate=x.coupling, lo90=x.lo90, hi90=x.hi90, ci_type="bootstrap 90 %", companion_median=x.matched_median, companion_q95=x.matched_q95,
            scale="coupling c of malignant cells to own tumour's stroma", comparable_across_cancers="partly (spread dependent)",
            notes=f"scheme {x.scheme}; share matched >= obs {x.matched_share_ge}; offset {x.offset_h:.2f} h ({x.offset_lo90:.2f} to {x.offset_hi90:.2f}); log amplitude ratio {x.log_amp_ratio:.2f} ({x.log_amp_lo90:.2f} to {x.log_amp_hi90:.2f}); host reliability {x.host_reliability:.3f}; boundary {x.boundary_type}")
    # A387 per cancer
    d = EXP / "A387_tumour_full_model/output/score/per_cancer_tests.csv"
    for _, x in rd(d).iterrows():
        gs = "14" if str(x.readout) == "14" else "core"
        base = dict(family="single_cell_stroma", amendment="A387", gene_set=gs, cancer=x.cancer, n=x.n, subtype=f"compartment: {x.kind}")
        add(d, readout_name="coupling_to_normal_stroma_c", estimate=x.coupling, lo90=x.coupling_lo90, hi90=x.coupling_hi90, ci_type="bootstrap 90 %",
            companion_median=np.nan, companion_q95=x.matched_q95, scale="coupling c, tumour compartment vs adjacent normal stroma", comparable_across_cancers="partly (spread dependent); cancer groups here are coarse (colorectal / lung / liver / prostate / other)",
            notes=f"share matched >= obs {g(x.matched_share_ge)}; responsive q95 {g(x.responsive_q95)}; responsive share >= obs {g(x.responsive_share_ge)}; p {x.p_coupling:.4f}; boundary {x.boundary_type}", **base)
        add(d, readout_name="loudness_ratio_vs_normal_stroma", estimate=x.loudness_ratio, lo90=x.loudness_lo90, hi90=x.loudness_hi90, ci_type="bootstrap 90 %",
            scale="amplitude ratio tumour / normal compartment (log ratio recommended)", comparable_across_cancers="yes (ratio)", **base)
        add(d, readout_name="peak_offset_h", estimate=x.peak_h, lo90=x.peak_lo90, hi90=x.peak_hi90, ci_type="bootstrap 90 %", scale="hours vs normal stroma",
            comparable_across_cancers="phase: common axis only", **base)
    d = EXP / "A387_tumour_full_model/output/score/part1_per_cancer.csv"
    for _, x in rd(d).iterrows():
        add(d, family="single_cell_stroma", amendment="A387 part 1", readout_name="pooled_complex_coupling_R_C", gene_set="14" if str(x.readout) == "14" else "core", cancer=x.cancer, subtype=f"compartment: {x.kind}",
            n=x.n, n_cohorts=x.cohorts, estimate=x.R_C, scale="complex-pooled coherence R_C with normal compartment", comparable_across_cancers="partly", notes=f"peak {x.peak_h:.2f} h; no interval")
    # A389 per organ (sample normal / tumour)
    d = EXP / "A389_class_phase_order/output/score/organs.csv"
    for _, x in rd(d).iterrows():
        add(d, family="single_cell_stroma", amendment="A389", readout_name=f"class_phase_{x.pair}", gene_set="14" if str(x.readout) == "14" else "core", cancer=x.organ, subtype=f"sample: {x.sample}",
            n=x.n, n_cohorts=x.units, estimate=x.peak_h, se=x.se_h, lo90=x.lo90, hi90=x.hi90, ci_type="bootstrap 90 %", scale="hours (peak offset of first class relative to second, e.g. endothelium - fibroblast)",
            comparable_across_cancers="phase: only within the common axis and against common-axis companions; organ-level (not cancer-type) labels", notes=f"R {x.R:.3f}; n = patients, units = cohorts; organ label from source (colon, lung, ...)")
    # A402b / A402c
    d = A401 / "a402b/d1_cancer.csv"
    t = rd(d)
    for _, x in t.iterrows():
        add(d, family="single_cell_composition", amendment="A402b", readout_name=f"{x.readout}_vs_stroma_phase_r_{x.set}", gene_set="14", cancer=x.cancer, n=x.patients, n_cohorts=x.cohorts,
            estimate=x.r, companion_median=x.matched_median, companion_q95=x.matched_q95, scale="correlation r of composition share with stroma-clock phase (companions on the same r scale; excess = r - null mean in notes)",
            comparable_across_cancers="yes (r vs its own matched null; excess recommended)", notes=f"excess {x.excess:.3f}; null mean {x.null_mean:.3f}, null sd {x.null_sd:.3f}; implied peak {x.implied_peak_h:.2f} h ({x.peak_lo90:.2f} to {x.peak_hi90:.2f}); p {x.p:.3f}; responsive median {x.responsive_median:.3f}, q95 {x.responsive_q95:.3f}; set {x.set}")
    d = A401 / "a402c/r1.csv"
    for _, x in rd(d).query("cancer != 'pooled'").iterrows():
        add(d, family="single_cell_covariate", amendment="A402c", readout_name="host_phase_split_half_reliability", gene_set="14", cancer=x.cancer, n=x.patients, estimate=x.rel_full,
            scale="host reliability (full)", comparable_across_cancers="yes (covariate)", notes=f"rho half {x.rho_half:.3f} (q10 {x.rho_q10:.3f}, q90 {x.rho_q90:.3f}); phase sd {x.phase_sd_h:.2f} h; splits {x.splits}")
    # A403 family
    def slopes(fn, amd, label, extra_col=None, filt=None):
        d = A401 / fn
        t = rd(d)
        for _, x in t.iterrows():
            if str(x.cancer) == "pooled":
                continue
            nm = f"{label}_{x.readout}"
            sub = ""
            note = f"p {x.p_two_sided:.3f}; bootstrap sd {x.boot_sd:.3f}; null sd {x.null_sd:.3f}"
            if extra_col is not None and extra_col in x.index:
                nm += f"_{x[extra_col]}"
            add(d, family="single_cell_immune", amendment=amd, readout_name=nm, gene_set="14", cancer=x.cancer, n=x.patients, n_cohorts=x.cohorts, estimate=x.slope, se=x.boot_sd,
                lo90=x.lo90, hi90=x.hi90, ci_type="bootstrap 90 % (percentile)", companion_median=g(x.get('matched_median')), companion_q05=g(x.get('matched_q05')), companion_q95=g(x.get('matched_q95')),
                scale="slope of tumour-stroma loudness on the readout (SD units, cohort-stratified)", comparable_across_cancers="yes (SD-unit slope); small cancers have wide intervals",
                notes=note + f"; responsive median {g(x.get('responsive_median')):.3f} q05 {g(x.get('responsive_q05')):.3f} q95 {g(x.get('responsive_q95')):.3f}; blind replication failed (A426), status C")
    slopes("a403b/d1.csv", "A403b", "colder_louder_slope")
    slopes("a403b/d2.csv", "A403b D2 (prolif adjusted)", "colder_louder_slope_prolif_adj")
    slopes("a403b/d4.csv", "A403b D4", "stroma_inflammation_slope")
    slopes("a403c/c2.csv", "A403c", "slope_loudness", extra_col="loudness")
    slopes("a416/k1.csv", "A416", "slope_class", extra_col="cls")
    slopes("a426/score/per_cancer.csv", "A426 (blind replication)", "colder_louder_slope")
    d = A401 / "a403c/c1.csv"
    for _, x in rd(d).query("cancer != 'pooled'").iterrows():
        add(d, family="single_cell_immune", amendment="A403c", readout_name="phase_explained_loudness_R2", gene_set="14", cancer=x.cancer, n=x.patients, estimate=x.r2,
            companion_median=x.matched_median, companion_q95=x.matched_q95, scale="R2 of loudness explained by phase", comparable_across_cancers="yes",
            notes=f"matched pct {x.matched_percentile}; responsive median {x.responsive_median:.3f} q95 {x.responsive_q95:.3f}; no interval")
    # A404 immune compartment coupling
    d = A401 / "score_a403_a405/a404_per_cancer.csv"
    t = rd(d)
    t["cancer"] = t.table.str.replace("cancer ", "", regex=False)
    for _, x in t.iterrows():
        gs = "14" if str(x.readout) == "14" else "core"
        base = dict(family="single_cell_immune", amendment="A404", gene_set=gs, cancer=x.cancer, n=x.n, subtype=f"compartment: {x.compartment}")
        add(d, readout_name="immune_coupling_to_normal_stroma", estimate=x.coupling, lo90=x.coupling_lo, hi90=x.coupling_hi, ci_type="bootstrap 90 %",
            scale="coupling c to patient normal stroma", comparable_across_cancers="partly (spread dependent); immune pairing does not exceed responsive companions",
            notes=f"corrected coupling {g(x.coupling_corrected):.3f} ({g(x.coupling_corrected_lo):.3f}-{g(x.coupling_corrected_hi):.3f}); host reliability {g(x.host_reliability):.3f}; boundary {x.boundary_type}", **base)
        add(d, readout_name="immune_log_amp_rel", estimate=x.log_amp_rel, lo90=x.log_amp_lo, hi90=x.log_amp_hi, ci_type="bootstrap 90 %", scale="log amplitude ratio to fibroblasts",
            comparable_across_cancers="yes (log ratio)", **base)
        add(d, readout_name="immune_offset_h", estimate=x.offset_h, lo90=x.offset_lo, hi90=x.offset_hi, ci_type="bootstrap 90 %", scale="hours", comparable_across_cancers="phase: common axis only", **base)
    # A410 / A411
    for fn, amd, nm in [("a410/per_cancer.csv", "A410", "cancer_cell_coupling_contribution_vs_lineage_retention_slope"),
                        ("a411/per_cancer.csv", "A411", "cancer_cell_coupling_contribution_vs_proliferation_slope")]:
        d = A401 / fn
        for _, x in rd(d).iterrows():
            add(d, family="single_cell_cancer_cells", amendment=amd, readout_name=nm, gene_set="14", cancer=x.cancer, n=x.patients, n_cohorts=x.cohorts, estimate=x.slope, lo90=x.lo90, hi90=x.hi90,
                ci_type="bootstrap 90 %", scale="slope per SD of readout on per-patient cancer-cell coupling contribution", comparable_across_cancers="yes (SD slope); intervals very wide",
                notes=f"p {x.p_two_sided:.3f}; mean contribution {x.mean_contribution:.3f}")
    # A414
    d = A401 / "a414/per_cancer.csv"
    for _, x in rd(d).iterrows():
        add(d, family="single_cell_immune", amendment="A414", readout_name=f"program_{x.readout}_vs_stroma_phase_r", gene_set="14", cancer=x.cancer, n=x.patients, n_cohorts=x.cohorts,
            estimate=x.excess, scale="excess correlation over null (r - null mean) of program with stroma-clock phase", comparable_across_cancers="yes (excess r)",
            notes=f"excess {x.excess:.3f}; null mean {x.null_mean:.3f}, null sd {x.null_sd:.3f}; implied peak {x.implied_peak_h:.2f} h; p {x.p:.3f}; no interval, no companion quantiles in file")



def subtype_extras():
    d = EXP / "A175_c1_pairing_strata/output/descriptives.csv"
    add(d, family="bulk_subtype", amendment="A175", readout_name="BRCA_pairing_luminal_minus_basalHER2_D_PAM50", gene_set="14", cancer="BRCA", subtype="luminal (A+B) vs basal+HER2",
        n=103, n_cohorts="TCGA", estimate=0.217, scale="corr difference", comparable_across_cancers="no (breast only)",
        notes="luminal 0.4084 (n 79), basal+HER2 0.1916 (n 24); p 0.080, null sd 0.162; value copied from descriptives.csv row text (note column)")
    d = EXP / "A304_cancer_gain_departure/output/a424/score/pam50.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_subtype", amendment="A424", readout_name="per_pair_gain_slope_on_proliferation_within_PAM50_" + x.model.replace(" ", "_"), gene_set="14", cancer="BRCA",
            subtype=str(x.strata), n=x.n, n_cohorts="TCGA", estimate=x.slope_prolif, scale="slope per SD proliferation, PAM50-stratified", comparable_across_cancers="no (breast only)", notes=f"p {x.p:.3f}")
    d = EXP / "A388_malignant_tumour_host/output/score/d388_2_breast_er.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_subtype", amendment="A388", readout_name="malignant_coupling_ER_minus_vs_plus_single_cell", gene_set="14" if str(x.readout) == "14" else "core", cancer="BRCA",
            subtype="ER+ vs ER-", n=x.n_ERplus + x.n_ERminus, estimate=x.d, lo90=x.d_lo, hi90=x.d_hi, ci_type="interval in file (level not stated)", scale="coupling difference at common spread d*",
            comparable_across_cancers="no (breast only)", notes=f"n ER+ {x.n_ERplus}, ER- {x.n_ERminus}; c ER- {x.c_ERminus:.3f}, ER+ {x.c_ERplus:.3f}; d* {x.d_star:.3f} (se {x.se_d_star:.3f})")
    d = EXP / "A170_sc_breast_er/output/tests.csv"
    for _, x in rd(d).iterrows():
        add(d, family="bulk_subtype", amendment="A170", readout_name="sc_coherence_ER_minus_vs_plus", gene_set=str(x.n_genes), cancer="BRCA", subtype="ER- vs ER+", n=x.n_er_neg + x.n_er_pos, estimate=x["T"],
            companion_median=x.null_mean, companion_q05=x.pseudo_q05, scale="coherence difference ER- minus ER+ (single cell pseudobulk)", comparable_across_cancers="no (breast only)",
            notes=f"n ER- {x.n_er_neg}, ER+ {x.n_er_pos}; null sd {x.null_sd:.3f}; MDE {x.MDE_80pct:.3f}; {x.specificity}")
    d = EXP / "A224_cis_copy_number/output/tests.csv"
    t = rd(d).iloc[0]
    add(d, family="bulk_subtype", amendment="A224", readout_name="LumA_minus_others_coherence_cis_CN_adjusted", gene_set="14", cancer="BRCA", subtype="LumA vs others", estimate=t.stat, companion_median=t.null_mean,
        companion_q95=t.pseudo_q95, scale="coherence difference at matched proliferation", comparable_across_cancers="no (breast only)", notes=f"unadjusted {t.stat_unadjusted:.3f}; attenuation {t.attenuation:.3f}; not clock-specific after adjustment")

# --------------------------------------------------------------------------------------------------------------------
def main():
    bulk_paired_tcga()
    bulk_tumour_only()
    single_cell()
    subtype_extras()
    T = pd.DataFrame(rows)[COLS]
    for c in ["n"]:
        T[c] = pd.to_numeric(T[c], errors="coerce")
    T.to_csv(HERE / "estimates.csv", index=False)
    cov = T.groupby(["family", "amendment", "readout_name", "gene_set"]).agg(
        cancers=("cancer", "nunique"), rows=("cancer", "size"), with_interval=("lo90", lambda s: int(s.notna().sum())),
        with_se=("se", lambda s: int(s.notna().sum())), with_companion=("companion_median", lambda s: int(s.notna().sum()))).reset_index()
    cov.to_csv(HERE / "coverage.csv", index=False)
    print(len(T), "rows;", T.family.value_counts().to_dict())


if __name__ == "__main__":
    main()
