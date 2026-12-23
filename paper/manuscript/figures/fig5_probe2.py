"""Second probe for the Figure 5 data map: needles per organ (both arms), psoriasis series, other lesions, slow death / ICU
alignment, pair phases. Prints key numbers. Aggregates only."""
from pathlib import Path
import numpy as np, pandas as pd
P = Path(__file__).resolve().parents[2]; E = P / "exploratory"; AF = E / "A558_group_baselines/output/after"
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
# 1 per-organ compass table: c, V, offset of both arms
cols = ["compartment", "donors_control", "donors_case", "c_control", "c_case", "V_control", "V_case", "log_V_ratio", "log_z2_ratio",
        "log_psi_ratio", "offset_diff_h", "offset_diff_h_lo", "offset_diff_h_hi", "d_star", "d_star_lo", "d_star_hi", "manifestation"]
tabs = []
for d in ["gtex_t2d", "gtex_obese", "gtex_htn", "gtex_ihd", "gtex_copd", "gtex_smoking", "gtex_depression", "age", "crohn_all",
          "taurus_groups", "skin_ad", "slow_deaths", "intensive_care", "brain_death"]:
    t = pd.read_csv(AF / d / "details/comparison.csv"); t = t[[c for c in cols if c in t]].assign(design=d); tabs.append(t)
organs = pd.concat(tabs); organs.to_csv(Path(__file__).parent / "data/fig5_organs_both_arms.csv", index=False)
print(organs.groupby("design").agg(n=("compartment", "size"), c_ctl=("c_control", "median"), c_case=("c_case", "median"),
      V_ratio=("log_V_ratio", "median"), off=("offset_diff_h", "median")).round(3))
# 2 psoriasis series
a = pd.read_csv(E / "A347_inflamed_skin/output/score/per_series.csv"); h = pd.read_csv(E / "A347_inflamed_skin/output/a451/score/per_series.csv")
f = pd.read_csv(E / "A347_inflamed_skin/output/score/families.csv"); fh = pd.read_csv(E / "A347_inflamed_skin/output/a451/score/families.csv")
print(a.groupby(["disease", "readout"]).offset_h.agg(["count", "median", "min", "max"]).round(2))
print(h.groupby("readout").offset_h.agg(["count", "median"]).round(2)); print(h.head(3))
print(f[f.family == "matched"][["disease", "readout", "clock_offset_h", "clock_placebo_sd_h", "q"]].round(3))
print(fh[fh.family == "matched"][["readout", "clock_offset_h", "clock_placebo_sd_h", "q"]].round(3))
b = pd.read_csv(E / "A336_two_readouts/output/part1/a183.csv"); print(b.head(8).round(3).to_string())
# 3 other lesions
print(pd.read_csv(E / "A542_other_skin_lesions/output/score/differences.csv").round(3).to_string())
print(pd.read_csv(E / "A254_paired_lesions/output/score_datasets.csv")[["dataset", "pairs", "offset_h", "lo90", "hi90"]].round(2))
g = pd.read_csv(E / "A479_disease_scan/output/gut_pool_series.csv"); print(g.round(2))
# 4 alignment and time course
print(pd.read_csv(E / "A554_slow_deaths/output/alignment.csv").round(3))
print(pd.read_csv(E / "A554_slow_deaths/output/estimates.csv").iloc[0, :26].to_string())
print(pd.read_csv(P / "results/figure_3/output/cues_lost/walltime_hosts.csv")[["cohort", "donors", "R", "p_R"]].round(3))
print(pd.read_csv(E / "A314_vent_walltime/output/groups.csv")[["group", "donors", "R", "p_R", "null_q95_R"]].round(3))
print(pd.read_csv(E / "A547_icu_time_constant/output/estimates.csv").round(3).to_string())
print(sorted(p.name for p in (E / "A547_icu_time_constant/output/a550").iterdir()))
# 5 pair phases
pp = pd.read_csv(P / "presentation/output/pair_phases/pairs.csv"); print(pp.shape, pp.columns.tolist()); print(pp[["fast", "ventilated", "brain_death"]].corr().round(3))
print(pd.read_csv(E / "A293_organisation_levels/output/part1/groups.csv")[["group", "n", "rho_clock", "matched_q95", "responsive_q95"]].round(3))
print(pd.read_csv(E / "A317_braindeath_confirm/output/sets.csv").groupby("family").D_rho.describe().round(3))
print(pd.read_csv(E / "A558_group_baselines/output/order_a317.csv").round(3))
