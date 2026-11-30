"""L0 of prompts/lung_local_input_2026-11-30.md: is "lung is different" an effect or a sample size?

Descriptive tabulation of stored aggregates. No clock value is computed; every input is an existing output CSV (read
only). For each readout of the "What has been seen" table: the lung's effect (with the interval as stored), the other
units' effects (median, range), the sample sizes, the lung's rank on effect and on n, and whether the median of the
other units lies inside the lung's interval. Only the Spearman correlations of stored per-tissue aggregates (A294: n
against own term and log own / matched ratio) are computed here.

Rank convention (column `overlap_note` repeats it): 1 = largest n; on the effect, 1 = largest value ("value"),
largest magnitude ("abs") or smallest ("low"), as stated per row. Ties get the minimum rank.
GTEx: tissue-level aggregates only, no per-donor rows.

    python l0_table.py
Output: ../output/l0_table.csv, ../output/l0_a294_n_correlation.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
OUT = HERE.parent / "output"
EX = PAPER / "exploratory"

COLS = ["row", "amendment", "readout", "unit_type", "lung_effect", "lung_lo", "lung_hi", "lung_n", "others_median",
        "others_min", "others_max", "n_units", "lung_rank_effect", "lung_rank_n", "overlap_note", "source"]


def rank(values: pd.Series, key, mode: str) -> float:
    """Rank of `key` in `values` (min rank for ties); mode value/abs: 1 = largest, low: 1 = smallest."""
    v = values.astype(float)
    if mode == "abs":
        v = v.abs()
    if mode == "low":
        v = -v
    return float(1 + (v > v[key]).sum())


def make_row(row, amend, readout, unit_type, df, lung, eff, n, mode, lo=None, hi=None, note="", src="",
             lung_n_override=None):
    """df indexed by unit; `eff` and `n` column names; `lung` the lung's index label (None: lung absent)."""
    e, nn = df[eff].astype(float), df[n].astype(float)
    others = e if lung is None else e.drop(index=lung, errors="ignore")
    if lung is None or lung not in df.index:
        le, ln, rk, rn = np.nan, np.nan, np.nan, np.nan
        llo = lhi = np.nan
        ov = "lung not in this readout"
    else:
        le, ln = e[lung], nn[lung]
        llo = df.loc[lung, lo] if lo else np.nan
        lhi = df.loc[lung, hi] if hi else np.nan
        rk, rn = rank(e, lung, mode), rank(nn, lung, "value")
        if np.isfinite(llo) and np.isfinite(lhi):
            ov = ("others' median inside lung's interval" if llo <= others.median() <= lhi
                  else "others' median OUTSIDE lung's interval")
        else:
            ov = "no interval stored for lung"
    ov = f"{ov}; rank on effect by {mode}; {note}".strip("; ")
    return dict(row=row, amendment=amend, readout=readout, unit_type=unit_type, lung_effect=le, lung_lo=llo,
                lung_hi=lhi, lung_n=ln, others_median=others.median(), others_min=others.min(),
                others_max=others.max(), n_units=len(df), lung_rank_effect=rk, lung_rank_n=rn, overlap_note=ov,
                source=src)


def a294():
    t = pd.read_csv(EX / "A294_floor/output/tissues.csv").set_index("tissue")
    n = pd.read_csv(PAPER / "results/figure_2/output/backbone/a104_gtex_tissues.csv").set_index("tissue").n
    t["n"] = n.reindex(t.index)
    assert t.n.notna().all()
    src = ("exploratory/A294_floor/output/tissues.csv (A294b, floor test); n = fast-death donors per tissue from "
           "results/figure_2/output/backbone/a104_gtex_tissues.csv")
    org = pd.read_csv(PAPER / "results/figure_2/output/organs/tissues.csv")
    lu = org[(org.tissue == "Lung") & (org.cohort == "fast")].iloc[0]
    rows = [
        make_row("A294 own term", "A294b", "own variation 2*psi (clock genes, fast deaths)", "GTEx tissue", t, "Lung",
                 "own", "n", "value", note=f"lung matched-set median {t.loc['Lung','own_matched_median']:.2f}, "
                 f"q95 {t.loc['Lung','own_matched_q95']:.2f}; no per-tissue interval stored", src=src),
        make_row("A294 coupling", "A294b", "coupling c (A104 row, fast deaths)", "GTEx tissue", t, "Lung",
                 "coupling", "n", "value", note="no interval in A294 table; organs/tissues.csv (different run) has "
                 f"lung fast coupling {lu.coupling:.3f} [{lu.coupling_lo:.3f}, {lu.coupling_hi:.3f}]", src=src),
        make_row("A294 log own/matched", "A294b", "log(own clock / own matched median)", "GTEx tissue", t, "Lung",
                 "log_ratio", "n", "value", note="no per-tissue interval stored (RP: tissue-bootstrap 90% only for "
                 "the median over tissues)", src=src),
    ]
    corr = []
    for k in ["own", "coupling", "log_ratio", "S"]:
        r = spearmanr(t.n, t[k])
        ro = spearmanr(t.drop(index="Lung").n, t.drop(index="Lung")[k])
        corr.append(dict(readout=k, tissues=len(t), spearman_n=r.statistic, p=r.pvalue,
                         spearman_n_without_lung=ro.statistic, p_without_lung=ro.pvalue))
    return rows, pd.DataFrame(corr)


def a437():
    t = pd.read_csv(EX / "celltype_organ_atlas/output/a437_tests.csv")
    t = t[t.test == "H437.1"].set_index("organ")
    ty = pd.read_csv(EX / "celltype_organ_atlas/output/a437_types.csv")
    t["ratio"] = t.circ_sd_clock / t.circ_sd_companion_median
    t["lo"] = t.circ_sd_companion_q05 / t.circ_sd_companion_median
    t["hi"] = t.circ_sd_companion_q95 / t.circ_sd_companion_median
    md = ty.groupby("organ").donors.median()
    t["n"] = t.types
    note = ("interval = companion-set 5-95% band of the same ratio (a null band, not a CI); n = cell types in the "
            f"organ's spread (donors per type, median: lung {md['lung']:.0f}, heart {md['heart']:.0f}, "
            f"liver {md['liver']:.0f}, kidney {md['kidney']:.0f}, colon {md['colon']:.0f}); only 5 organs; "
            f"fraction of companion sets tighter than the clock: lung {t.loc['lung','frac_companion_sd_below_clock']:.2f}")
    return [make_row("A437 type-offset spread", "A437", "circular SD of type offsets, clock / companion median",
                     "organ (A429 atlas)", t, "lung", "ratio", "n", "low", lo="lo", hi="hi", note=note,
                     src="exploratory/celltype_organ_atlas/output/{a437_tests.csv,a437_types.csv}")]


def a317_a332():
    lo = pd.read_csv(EX / "A317_braindeath_confirm/output/posthoc_loto.csv")
    full = lo.set_index("dropped").loc["none", "rho_pm"]
    lo = lo[lo.dropped != "none"].set_index("dropped")
    lo["influence"] = full - lo.rho_pm  # fall of the agreement when the tissue is removed
    vent = pd.read_csv(PAPER / "presentation/output/organs/couplings_ventilated.csv").set_index("tissue").n
    lo["n"] = vent.reindex(lo.index)
    r1 = make_row("A317 order agreement, leave-one-tissue-out", "A317 note", "rho(ventilated, fast) with all minus without "
                  "tissue", "GTEx tissue (12 body tissues)", lo, "Lung", "influence", "n", "value",
                  note=f"TEST STATISTIC of a correlation over 65 pairs (full {full:.3f}; lung dropped "
                  f"{lo.loc['Lung','rho_pm']:.3f}), an influence not an effect size; no interval stored; n = "
                  "ventilated donors per tissue (presentation/output/organs/couplings_ventilated.csv)",
                  src="exploratory/A317_braindeath_confirm/output/posthoc_loto.csv")
    d2 = pd.read_csv(EX / "A317_braindeath_confirm/output/d2_per_organ.csv").set_index("tissue")
    d2["n"] = vent.reindex(d2.index)
    r2 = make_row("A332 D2 brain-death phase shift", "A332 D2", "phase change organ donors minus ventilated post-mortem (h)",
                  "GTEx tissue (12)", d2, "Lung", "phase_change_h", "n", "abs", lo="phase_lo90_h", hi="phase_hi90_h",
                  note="effect in hours (not a test statistic); donor-bootstrap 90% interval, not adjusted over 12 "
                  "organs; pairs per tissue 10-11; n = ventilated donors (smaller arm; organ donors drawn to 79)",
                  src="exploratory/A317_braindeath_confirm/output/d2_per_organ.csv")
    return [r1, r2]


def a111():
    man = pd.read_csv(EX / "A322_conflicting_drives/output/ratios.csv")
    man["unit"] = "Manella " + man.tissue
    man["n"] = man.n_AL + man.n_DF
    xin = pd.read_csv(EX / "A322_conflicting_drives/output/xin/ratios.csv")
    xin["unit"] = "Xin " + xin.tissue
    xin["n"] = xin.n_NRF + xin.n_DRF
    d = pd.concat([man, xin]).set_index("unit")
    d["shift"] = (d.shift_h + 12) % 24 - 12
    return [make_row("A111/A322/A324 feeding shift", "A111, A322, A324", "untimed phase shift under inverted feeding (h, wrapped)",
                     "mouse tissue x dataset", d, "Manella Lung", "shift", "n", "abs",
                     note="effect in hours; no interval for the shift stored (only for the amplitude ratio); Manella has "
                     "3 tissues, Xin 4 (no lung); n = mice, tied within dataset (24+24 per tissue); lung 1.90 h lies "
                     "with heart 1.59 and kidney 2.49, away from liver 11.3-11.7 and WAT 10.6; same CSV as "
                     "A324 RP text", src="exploratory/A322_conflicting_drives/output/{ratios.csv,xin/ratios.csv}")]


def fetal():
    l1 = pd.read_csv(EX / "A243_fetal_organs_pooled/output/l1.csv")
    a = l1[l1.test.str.endswith(":all")].copy()
    a["organ"] = a.test.str.split(":").str[0]
    a = a.set_index("organ")
    r1 = make_row("A243 fetal clock-shaped covariation", "A243", "signed C, pooled fetuses (14 genes)", "fetal organ (4)", a,
                  "lung", "C", "n", "value", note="no interval stored (lung matched q95 "
                  f"{a.loc['lung','matched_q95']:.3f}; p {a.loc['lung','p']:.4f}); lung 2nd on C, 3rd on n; "
                  "adrenal (A242) not in this CSV", src="exploratory/A243_fetal_organs_pooled/output/l1.csv")
    c = pd.read_csv(EX / "A438_fetal_composition/output/score/c.csv")
    c = c[c.variant == "primary"]
    c = c[c.test.isin(["dv:all", "liver:all"])].copy()
    c["organ"] = ["adrenal (del Valle)", "liver"]
    r2 = make_row("A438 composition-adjusted C", "A438", "C after marker-class adjustment (3 components)",
                  "fetal organ", c.set_index("organ"), None, "C", "n", "value",
                  note="lung was not scored in A438: no lung value exists (liver C 0.426, fragile to the "
                  "composition model; adrenal robust); lung robustness to composition is not decided here",
                  src="exploratory/A438_fetal_composition/output/score/c.csv")
    g = pd.read_csv(EX / "A269_fetal_organs_drive/output/l1.csv")
    g = g[g.test.isin(["lung:core", "liver:core"])].copy()
    g["organ"] = g.test.str.split(":").str[0]
    g = g.set_index("organ")
    r3 = make_row("A269 fetal core loop (no PER1, PER2, NR1D1)", "A269", "C on 11-gene core loop", "fetal organ (2)", g,
                  "lung", "C", "n", "value", note="lung p 0.060 (fail), liver p 0.009 but not above responsive q95; "
                  "adrenal 0.417 (n 34) is in RP text only (A266), not in this CSV; extra row beyond the prompt table",
                  src="exploratory/A269_fetal_organs_drive/output/l1.csv")
    return [r1, r2, r3]


def tumours():
    rows = []
    a423 = pd.read_csv(EX / "A401_cancer_timekeeping/output/a423/score/d423_3_per_cancer.csv")
    a423 = a423[a423.readout.astype(str) == "14"].set_index("cancer")
    rows.append(make_row("A423 purified cancer cells (c_HIGH)", "A423", "coupling to tumour-stroma host (14 genes)",
                         "cancer type (16 strata)", a423, "LUAD", "coupling_epi_high", "patients_epi_high", "value",
                         note="lung = LUAD; others include lung_mixed; no interval stored (per-cancer z vs matched: "
                         f"LUAD {a423.loc['LUAD','z_epi_high']:.2f}); class E subgroup",
                         src="exploratory/A401_cancer_timekeeping/output/a423/score/d423_3_per_cancer.csv"))
    a440 = pd.read_csv(EX / "A401_cancer_timekeeping/output/a440/decomposition.csv")
    a440 = a440[a440.compartment == "cancer_cells_c_HIGH"].set_index("cancer")
    rows.append(make_row("A440 cancer-cell coupling", "A440", "coupling c, c_HIGH half, matched median in note",
                         "cancer type (16 strata)", a440, "LUAD", "coupling", "patients", "value",
                         note=f"lung = LUAD; no interval stored; LUAD z2 {a440.loc['LUAD','z2']:.3f} vs matched "
                         f"{a440.loc['LUAD','matched_median_z2']:.3f}; LUAD c vs its matched median "
                         f"{a440.loc['LUAD','matched_median_coupling']:.3f}",
                         src="exploratory/A401_cancer_timekeeping/output/a440/decomposition.csv"))
    m = pd.read_csv(EX / "A401_cancer_timekeeping/output/a447/score/matrix.csv")
    m = m[(m.unit == "cancer_cells") & (m.readout.astype(str) == "14")].set_index("cancer")
    rows.append(make_row("A447 cancer-cell coupling", "A447", "coupling c to tumour-stroma host (14 genes)",
                         "cancer type (16 strata)", m, "LUAD", "coupling", "n", "value",
                         note=f"lung = LUAD; no interval stored; C {m.loc['LUAD','C']:.3f} (matched q95 "
                         f"{m.loc['LUAD','matched_q95']:.3f}); LUAD has the 2nd-largest patient number (BRCA 112 is largest); "
                         "not beyond Holm over 14 cancers (RP, A427 P3)",
                         src="exploratory/A401_cancer_timekeeping/output/a447/score/matrix.csv"))
    pc = pd.read_csv(EX / "A428_clock_levels_stress_cn/output/a439/per_cancer.csv")
    for k, nm in [("Delta_mal (D2)", "cancer cells"), ("Delta_fib (D3f)", "fibroblasts")]:
        x = pc[(pc.contrast == k) & (pc.variant == "GC")].set_index("cancer")
        rows.append(make_row(f"A439 GC programme, {nm}", "A439", f"GC score, tumour minus adjacent normal, {nm} (log2)",
                             "cancer type (organ)", x, "lung", "a", "patients", "abs", lo="ci_lo", hi="ci_hi",
                             note="effect = tumour-vs-normal difference; intervals REML+HKSJ (95%) or +-2 SE for "
                             "single cohorts; strata of 4-8 patients are noisy",
                             src="exploratory/A428_clock_levels_stress_cn/output/a439/per_cancer.csv"))
    return rows


def a442():
    s = pd.read_csv(EX / "celltype_organ_atlas/output/a442/a442_posthoc_rna_share.csv").set_index("organ")
    return [make_row("A442 myeloid RNA share (post hoc)", "A442 post hoc", "median myeloid share of RNA per donor",
                     "organ (Census)", s, "lung", "myeloid_rna_median", "donors", "value",
                     note="a composition fact, not a clock effect; no interval (q90 stored); lung 2nd on donors "
                     "(breast 311, lung 255)", src="exploratory/celltype_organ_atlas/output/a442/a442_posthoc_rna_share.csv")]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    r294, corr = a294()
    rows = r294 + a437() + a317_a332() + a111() + fetal() + tumours() + a442()
    t = pd.DataFrame(rows)[COLS]
    t.to_csv(OUT / "l0_table.csv", index=False, float_format="%.4g")
    corr.to_csv(OUT / "l0_a294_n_correlation.csv", index=False, float_format="%.4g")
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.float_format", "{:.3g}".format):
        print(t.drop(columns=["overlap_note", "source", "unit_type", "readout", "amendment"]).to_string(index=False))
        print(corr.to_string(index=False))


if __name__ == "__main__":
    main()
