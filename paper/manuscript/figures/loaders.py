"""Loaders of the data behind Figures 6 and 7 (and their supplements). Aggregates read from output tables; per-sample
public data (TCGA tumour / normal, tumour single-cell pseudobulks) loaded on demand. Nothing here is GTEx per-donor.

Every function was run; see notes/data_fig6.md and notes/data_fig7.md for what they return.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from _common import EXP, PAPER, csv

sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "results/figure_5/scripts/cancer"))
sys.path.insert(0, str(EXP / "A138_cancer_estimability/scripts"))
H = 24.0 / (2 * np.pi)
FRAMES = EXP / "A470_compass_port_check/output/e3_frames"
SPLIT = EXP / "A401_cancer_timekeeping/output/a423/cache"
STROMA = ("tumour:fibroblast", "tumour:endothelial", "tumour:mural")
CC = "tumour:epi_high"


def clock_genes():
    from clocksync.waveform import gtex
    return list(gtex().genes)


# ---------------------------------------------------------------- Figure 6: bulk TCGA
def tcga_pairs() -> pd.DataFrame:
    """One row per (cancer, patient): complex clock states of the tumour and of the same patient's normal tissue on one
    projector, centred within sample type (so the absolute phase is relative: compare tumour with normal, never with
    hours). Columns cancer, patient, zt, zn (complex), phase_t_h, phase_n_h (angle * 24 / 2pi, [0, 24)), gated.
    The |complex correlation| of the two columns (Poisson-corrected) is the registered pairing."""
    import q3_lib as q
    rows = []
    case_by = {}
    s = q.sh.load_tcga()
    for c, u in q.tcga_states().items():
        case, _ = q.sh.pair_frames(s, c)
        for p, a, b in zip(case.index, u["za"], u["zb"]):
            rows.append(dict(cancer=c, patient=p, zt=a, zn=b, phase_t_h=(np.angle(a) * H) % 24,
                             phase_n_h=(np.angle(b) * H) % 24, gated=u["gated"]))
    return pd.DataFrame(rows)


def tcga_expression() -> pd.DataFrame:
    """Raw paired expression table (1,034 rows = 517 patients x tumour/normal): unit, condition, cohort, depth, 14 clock
    genes (counts), age/stage/histology."""
    import q3_lib as q
    return q.sh.load_tcga()


def pairing_per_cancer() -> pd.DataFrame:
    """Per cancer: pairing statistic, permutation-null mean, p, n pairs (A138 H138.4); the four blind additions A401 in
    `a401_additions` (STAD, ESCA, HNSC, LUSC). Pooled row in `pairing_pooled`."""
    u = csv("exploratory/A138_cancer_estimability/output/score/per_unit.csv").query("hypothesis == 'H138.4'")
    return u[["unit", "n", "statistic", "null_mean", "p", "gated"]].rename(columns={"unit": "cancer"}).reset_index(drop=True)


def pairing_pooled() -> pd.Series:
    t = csv("exploratory/A138_cancer_estimability/output/score/tests.csv").set_index("hypothesis").loc["H138.4"]
    return t[["n_units", "n_cohorts", "statistic", "null_mean", "null_sd", "null_q95", "companion_q95", "companion_median", "p"]]


def pairing_gene_sets() -> pd.DataFrame:
    """Per cancer (10 TCGA): registered pairing, PER-free pairing, median / q95 of the 200 responsive sets, median of the
    expression-matched 14-gene sets (A285, A320; A138 output/responsive/per_cancer.csv). The pooled rows (permutation null,
    matched and responsive q95) are in `pairing_pooled_sets`."""
    return csv("exploratory/A138_cancer_estimability/output/responsive/per_cancer.csv")


def pairing_pooled_sets() -> pd.DataFrame:
    return csv("exploratory/A138_cancer_estimability/output/responsive/h138_4_responsive.csv")


def a401_additions() -> pd.DataFrame:
    """Bulk pairing of the four cancers added blind (STAD, ESCA, HNSC, LUSC) and of the ten TCGA cancers, next to the
    cancer-cell coupling c_mal (A401 per_cancer; two rows per cancer = two readouts, take readout '14')."""
    d = csv("exploratory/A401_cancer_timekeeping/output/score/per_cancer.csv")
    d = d.drop_duplicates("cancer", keep="first")
    return d[["cancer", "patients", "tcga", "bulk_pairing", "a83_share", "c_mal", "c_lo90", "c_hi90", "z_mal"]]


def a427_pairing_forest() -> pd.DataFrame:
    f = csv("exploratory/A427_cancer_meta/output/forest_long.csv")
    return f[f.readout == "P1_bulk_pairing"]


def breast_surgery() -> pd.DataFrame:
    """A200 living breast cohort, one row per patient (public GSE233242): recorded resection hour and internal time with
    the 13:00 rule (hours), error. Tumour alone / normal alone are not stored per patient (summary only)."""
    return pd.read_csv(PAPER / "presentation/output/living/breast_patients.csv")


def breast_summary() -> pd.DataFrame:
    return pd.concat([csv("exploratory/A200_breast_surgery_rerun/output/tests.csv"),
                      csv("exploratory/A200_breast_surgery_rerun/output/secondary.csv")])


def breast_null() -> pd.DataFrame:
    return pd.read_csv(PAPER / "presentation/output/living/breast_null.csv")


# ---------------------------------------------------------------- Figure 6: inside tumours
A447 = "exploratory/A401_cancer_timekeeping/output/a447/score/"


def class_coherence() -> pd.DataFrame:
    """Pooled C per cell class inside tumours (14 genes) with matched / responsive q95 and the clock-specific flag, plus the
    median per-cancer coupling c (A447 matrix)."""
    t = csv(A447 + "tests.csv").query("readout == '14'").set_index("unit")
    m = csv(A447 + "matrix.csv").query("readout == '14'")
    t["median_c"] = m.groupby("unit").coupling.median()
    t["n_cancers_c"] = m.groupby("unit").coupling.count()
    return t


def class_matrix() -> pd.DataFrame:
    return csv(A447 + "matrix.csv").query("readout == '14'")


def healthy_class_coupling() -> pd.DataFrame:
    """Healthy reference at a common spread (A453, c*, 14 genes): per organ fit and family (SV, par, mye, lym). Healthy
    coherence C per class is NOT tabulated anywhere (only c / gain per type, A429 `celltype_organ_atlas/output/score_types.csv`)."""
    return csv("exploratory/A401_cancer_timekeeping/output/a453/score/descriptive.csv")


def stroma_needle() -> pd.DataFrame:
    """A387 part 2: tumour fibroblast / endothelium / epithelium read on the patient's normal-stroma host. Columns peak_h
    (+ = tumour later; clocksync sign: the figure convention is peak time, offset_h has the opposite sign), peak_lo90/hi90,
    log_amp_ratio (+lo90 / hi90) = volume ratio tumour / normal, coupling and normal_coupling, matched_q95."""
    t = csv("exploratory/A387_tumour_full_model/output/score/part2_tests.csv")
    t["readout"] = t.readout.astype(str)
    t["volume_ratio"] = np.exp(t.log_amp_ratio)
    t["volume_lo90"], t["volume_hi90"] = np.exp(t.log_amp_lo90), np.exp(t.log_amp_hi90)
    return t[["kind", "readout", "n", "coupling", "coupling_lo90", "coupling_hi90", "normal_coupling", "peak_h", "peak_lo90",
              "peak_hi90", "volume_ratio", "volume_lo90", "volume_hi90", "matched_q95"]]


def stroma_sharing_forest(core=False) -> pd.DataFrame:
    f = csv("exploratory/A427_cancer_meta/output/forest_long.csv")
    return f[f.readout == ("P2_stroma_P401_core" if core else "P2_stroma_P401")]


def clock_gene_changes() -> pd.DataFrame:
    """Per gene x TCGA project: paired log fold change tumour / adjacent (log2? as in the A221 table), and the GTEx-design
    value. 13 projects; ordering by acrophase = the waveform's psi."""
    d = csv("exploratory/A221_tumour_normal_levels/output/per_gene_project.csv")
    from clocksync.waveform import gtex
    w = gtex()
    d["peak_h"] = d.gene.map(dict(zip(w.genes, (np.asarray(w.psi) * H) % 24)))
    return d


def gc_by_compartment() -> pd.DataFrame:
    """A439 glucocorticoid-target programme, tumour minus adjacent, GC variant adjusted: estimate, interval and the gene-set
    q05 / median / sd (companions per set in a439/companions_pooled.csv)."""
    p = csv("exploratory/A428_clock_levels_stress_cn/output/a439/pooled.csv")
    p = p[(p.variant == "GC") & p.adjusted & p.contrast.isin(["Delta_mal (D2)", "Delta_fib (D3f)", "Delta_endo (D3e)", "Delta_E"])]
    return p.assign(compartment=p.contrast.map({"Delta_mal (D2)": "cancer cells", "Delta_fib (D3f)": "fibroblasts",
                                                "Delta_endo (D3e)": "endothelium", "Delta_E": "normal epithelium"}))


def gc_companions() -> pd.DataFrame:
    c = csv("exploratory/A428_clock_levels_stress_cn/output/a439/companions_pooled.csv")
    return c[c.contrast.isin(["Delta_mal (D2)", "Delta_fib (D3f)", "Delta_endo (D3e)", "Delta_E"])]


def per1_vs_gc() -> pd.DataFrame:
    """A433 design D2 (cancer cells, 17 cohorts): per cohort the PER1 tumour-minus-adjacent change (delta_unadj) and the
    glucocorticoid-programme change (dS_mean of the GC model). Pooled slope b 0.727 and share in a433/tests.csv."""
    d = csv("exploratory/A428_clock_levels_stress_cn/output/a433/per_gene_cohort.csv")
    d = d[(d.design == "D2") & (d.gene == "PER1") & (d.model == "GC")]
    return d[["cohort", "cancer", "n", "delta_unadj", "se_delta_unadj", "dS_mean", "dS_se"]]


# ---------------------------------------------------------------- Figure 7
A513 = "exploratory/A513_cancer_classes/output/"


def classes() -> pd.DataFrame:
    """Per cancer registered class and compass numbers (A513): n, class, coupling (compass), e3_c / e3_hi (half-sample), a423_c /
    a423_lo90 / a423_hi90 (purified, tumour-stroma host), p_LR_adj_run (pattern), beats_gene_sets, detached_compass."""
    return csv(A513 + "classes.csv")


def cancer_vs_fibroblast() -> pd.DataFrame:
    """A524 per cancer: cancer cells minus fibroblasts (coupling at a common spread; estimate, sd, z, p), q05 of Z for the
    off-plane and responsive families, class. 10 cancers."""
    return csv(A513 + "a524/per_cancer.csv")


def a524_tests() -> pd.Series:
    return csv(A513 + "a524/tests.csv").iloc[0]


def a524_families() -> pd.DataFrame:
    """Per cancer x family x draw: the contrast on the 200 off-plane planes and 200 responsive sets next to the clock
    (columns source, family, cancer, axis, estimate, sd, z). Filter axis == 'coupling'."""
    m = csv(A513 + "a524/moments.csv")
    return m[m.axis == "coupling"]


def arm_couplings() -> pd.DataFrame:
    """Both arms' coupling per cancer on the tumour endothelium+mural host: cancer cells (A423 purified, compass `coupling`
    of classes.csv / a513 reading) and fibroblasts (compass reading.csv of each cancer, compartment tumour:fibroblast)."""
    rows = []
    for c in sorted(p.name for p in (EXP / "A513_cancer_classes/output/cancer").iterdir()):
        f = EXP / "A513_cancer_classes/output/cancer" / c / "reading.csv"
        if not f.exists():
            continue
        r = pd.read_csv(f).set_index("compartment")
        for comp, lab in ((CC, "cancer cells"), ("tumour:fibroblast", "fibroblasts"), ("tumour:endothelial", "endothelium"),
                          ("tumour:mural", "mural")):
            if comp in r.index:
                x = r.loc[comp]
                rows.append(dict(cancer=c, unit=lab, n=x.n, coupling=x.coupling, lo=x.coupling_lo, hi=x.coupling_hi,
                                 volume=x.rel_amplitude, offset_h=x.offset_h))
    return pd.DataFrame(rows)


def coherence_matrix() -> pd.DataFrame:
    """A447 per cancer x unit: coherence C (matched_q95, responsive_q95, clock_specific), coupling, n."""
    return class_matrix()


def cross_half() -> pd.DataFrame:
    """A486 per cancer: cross-half C_x against whole-sample C (C_sum) with matched q95 and p (units cancer, fibroblast; 14 genes)."""
    d = csv("exploratory/A486_cell_synchrony/output/score/per_cancer.csv")
    return d[d.readout.astype(str) == "14"]


def cross_site() -> pd.DataFrame:
    return csv("exploratory/A494_tumour_sites/output/score/tests.csv")


def colon_epithelia() -> pd.DataFrame:
    """A445 colon (units.csv): unit cancer_cells (C 0.016, 71), normal = adjacent normal epithelium (0.743, 61), cn_normal =
    copy-number-normal tumour epithelium (0.632, 33); columns C, p, matched_q95, responsive_q95, clock_specific. Paired
    difference normal - cancer (34 patients) in q1.csv."""
    return csv("exploratory/A401_cancer_timekeeping/output/a445/score/units.csv")


A529 = "exploratory/A529_cell_lines/output/score/"


def cell_lines() -> dict:
    """A529: pooled C of 1,175 cancer lines (tests), per lineage (per_lineage: lineage, n, C, matched_q95, responsive_q95),
    reference lines (reference: Lymphoid, Myeloid, ... and fibroblast lines), post hoc plane shape in
    A529/output/posthoc_shape/plane.csv. A532 pre-mRNA lead: A532_ccle_lead/output/score/leads.csv (ccle_pooled delta 0.61 h
    (0.43-0.80), gtex_skin 2.04 (1.77-2.35) as split_delta / split_lo / split_hi) and companion_summary.csv."""
    return dict(pooled=csv(A529 + "tests.csv"), lineage=csv(A529 + "per_lineage.csv"), reference=csv(A529 + "reference.csv"),
                lead=csv("exploratory/A532_ccle_lead/output/score/leads.csv"))


def bulk_pairing_vs_class() -> pd.DataFrame:
    """Per cancer bulk pairing (A138 + A401 additions) with the purified coupling (A513 classes) for the Fig 7e scatter."""
    return a401_additions().merge(classes()[["cancer", "class", "a423_c", "a423_lo90", "a423_hi90", "e3_c", "e3_hi"]],
                                  on="cancer", how="left")


def cc_fibroblast_tables(cancer: str) -> pd.DataFrame:
    """Pseudobulk counts of the 14 clock genes per patient and compartment for one cancer: purified cancer cells
    (`tumour:epi_high`, A423 HIGH half) and the tumour stroma (fibroblast, endothelial, mural) of the same patients, as the
    A513 compass input. Columns donor (cohort|patient), compartment, stratum (cohort x chemistry), n_cells, depth, genes."""
    import glob
    from _common import DATA
    cache = DATA / f"pb14_{cancer}.parquet"  # public single-cell pseudobulk, 14 clock genes only (about 30 s to build)
    if cache.exists():
        return pd.read_parquet(cache)
    genes = clock_genes()
    fr = pd.read_parquet(FRAMES / f"{cancer}.parquet", columns=["donor", "compartment", "stratum", "n_cells", "depth"] + genes)
    st = fr[fr.compartment.isin(STROMA)]
    parts = []
    for f in sorted(glob.glob(str(SPLIT / "split_*.parquet"))):
        p = pd.read_parquet(f, columns=["donor", "compartment", "n_cells", "depth"] + genes)
        parts.append(p[(p.compartment == CC) & p.donor.isin(set(fr.donor))])
    h = pd.concat(parts, ignore_index=True)
    h["stratum"] = h.donor.map(fr.drop_duplicates("donor").set_index("donor").stratum)
    st = st[st.donor.isin(set(h.donor))]
    t = pd.concat([h, st], ignore_index=True)
    n = t.groupby("donor").compartment.nunique()
    t = t[t.donor.isin(n.index[n >= 2])].reset_index(drop=True)
    DATA.mkdir(exist_ok=True)
    t.to_parquet(cache)
    return t


def stroma_phase(t: pd.DataFrame, cancer: str = "") -> pd.Series:
    """Per patient the clock phase [h] (angle * 24 / 2pi, [0, 24)) of the host state built from the stromal anchors with
    clocksync (`Dataset.host`): the 'patient's time' to colour cancer-cell or fibroblast rings by."""
    import clocksync as cs
    anc = [a for a in STROMA if t[t.compartment == a].donor.nunique() >= 5]
    ds = cs.Dataset(t, anchors=anc, waveform=cs.gtex(), mixed_strata=True, name=f"map_{cancer}")
    h = ds.host()
    return pd.Series(np.angle(h.x.to_numpy() + 1j * h.y.to_numpy()) * H % 24, index=h.index.astype(str))


def rings(t: pd.DataFrame, compartment: str, phase: pd.Series | None = None, n_bins=12, min_n=5):
    """Phase-ring matrix (genes in reference-peak order x bins) for one compartment of a `cc_fibroblast_tables` table.
    phase None: leave-one-out phase from the other 13 genes of the same compartment; or the patient's stroma phase
    (`stroma_phase`) to show whether the compartment follows it. Returns (matrix, gene order, peak hours)."""
    import rings as R
    from clocksync.waveform import gtex
    genes = clock_genes()
    x = t[t.compartment == compartment].reset_index(drop=True)
    y = R.log_fractions(x, genes)
    ph = None if phase is None else x.donor.map(phase).to_numpy(float)
    ok = np.ones(len(x), bool) if ph is None else np.isfinite(ph)
    return R.leave_one_out(y[ok], genes, gtex(), strata=x.stratum[ok].to_numpy(), n_bins=n_bins, min_n=min_n,
                           phase=None if ph is None else ph[ok])
