"""A620: could the specificity checks of the disease contrasts have seen a change that matters?

Reads saved tables only. Each reading of a clock volume (log variance ratio) or hour gets the floor F of its gene sets (the
smallest change that passes both families) and is sorted by the rule of the registration. Writes readings.csv (all readings),
flagged.csv (label p < 0.05, gene sets not passed) and summary.csv (what the check costs, per route and axis).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parents[1] / "output"
MARGIN = {"volume": 2 * np.log(1 / 0.8), "hour": 1.0}
Z95 = norm.ppf(0.975)
GROUPS = ("A558_group_baselines/output/after/*/details", "A558_group_baselines/output/untimed/*/details",
          "A560_crohn_macrophage/output/*/details", "A565_brain_disease/output/*/details",
          "A566_als_nygc/output/*/details", "A568_psych_regions_compass/output/*/details",
          "A590_several_tissues/output/*/details")
PAIRS = ("A478_full_rerun/output/lesion_*", "A478_full_rerun/output/e4_psoriasis*", "A479_disease_scan/output/gut_*",
         "A479_disease_scan/output/taurus_pair_*")
SKIP = ("_cal02", "_auto", "_neuron", "mouse_", "power", "smoke", "hour_of_death", "mixed")


def folders(patterns):
    for pattern in patterns:
        for f in sorted(ROOT.glob(pattern)):
            name = str(f.relative_to(ROOT))
            if f.is_dir() and not any(s in name for s in SKIP):
                yield f, name.split("/")[0].split("_")[0], (f.parent if f.name == "details" else f).name


def two_groups():
    for f, source, name in folders(GROUPS):
        # intensive care is read without recorded times ('untimed'), never from 'after'
        if source == "A558" and name.startswith("intensive_care") and "after" in f.parts:
            continue
        table = pd.read_csv(f / "comparison.csv")
        for _, r in table.iterrows():
            for axis, value, sd, p, adj, key in (
                    ("volume", "log_z2_ratio", "sd_null_volume", "p_log_z2", "p_volume_adj", "volume"),
                    ("hour", "offset_diff_h", "sd_null_offset", "p_offset", "p_offset_adj", "offset")):
                if key + "_gene_sets_z95" not in table or not np.isfinite(r.get(value, np.nan)):
                    continue
                floor = r[f"{key}_gene_sets_z95"] * r[sd]
                yield dict(source=source, route="two groups", contrast=name, unit=r.compartment, axis=axis, change=r[value],
                           sd=r[sd], p=r[p], p_adj=r.get(adj), floor_down=floor, floor_up=floor,
                           passed=r[f"gene_sets_{key}"] == "beats")


def lesions():
    for f, source, name in folders(PAIRS):
        for _, r in pd.read_csv(f / "pairs.csv").iterrows():
            unit = f"{r.case} / {r.reference}"
            up = r.p_log_var_ratio_greater
            yield dict(source=source, route="lesion (compass)", contrast=name, unit=unit, axis="volume",
                       change=r.log_var_ratio, sd=r.se, p=2 * min(up, 1 - up), floor_down=np.inf,
                       floor_up=max(r.log_var_ratio_matched_q95, r.log_var_ratio_responsive_q95),
                       passed=bool(r.log_var_ratio_beats_gene_sets))
            sd = abs(r.offset_h / r.offset_z) if r.offset_z else np.nan
            floor = max(r.offset_matched_z95, r.offset_responsive_z95) * sd
            yield dict(source=source, route="lesion (compass)", contrast=name, unit=unit, axis="hour", change=r.offset_h, sd=sd,
                       p=r.p_offset, floor_down=floor, floor_up=floor, passed=r.offset_sets == "beats")


def older():
    for _, r in pd.read_csv(ROOT / "A254_paired_lesions/output/score_datasets.csv").iterrows():
        base = dict(source="A254", route="lesion (A254)", contrast=r.dataset, unit=r.disease)
        yield base | dict(axis="volume", change=r.r, sd=r.r_se, p=r.p_r_two_sided, p_adj=r.p_r_holm,
                          floor_down=-min(r.matched_r_q05, r.responsive_r_q05),
                          floor_up=max(r.matched_r_q95, r.responsive_r_q95), passed=r.r_clock_specific == True)  # noqa: E712
        floor = max(r.matched_abs_offset_q95, r.responsive_abs_offset_q95)
        yield base | dict(axis="hour", change=r.offset_h, sd=(r.hi90 - r.lo90) / (2 * norm.ppf(0.95)), p=r.p_offset_two_sided,
                          p_adj=r.p_offset_holm, floor_down=floor, floor_up=floor, passed=r.offset_clock_specific == True)  # noqa: E712
    d = pd.read_csv(ROOT / "A545_bodywide_dampening/output/score/tests.csv")
    for _, r in d[(d.variant == "main") & d.Q.notna()].iterrows():
        floor = -min(r.matched_q05, r.responsive_q05)
        yield dict(source="A545", route="body-wide loss (GTEx)", contrast=r.condition, unit="all organs", axis="volume",
                   change=r.Q, sd=r.null_sd_Q, p=r.Q_p, p_adj=r.Q_p_holm, floor_down=floor, floor_up=np.nan,
                   passed=r.Q < -floor)
    r = pd.read_csv(ROOT / "A555_copd_second_cohort/output/score/tests.csv").iloc[0]
    floor = -min(r.matched_q05, r.responsive_q05)
    yield dict(source="A555", route="loss (A555)", contrast="copd lung", unit="lung", axis="volume", change=r.L, sd=r.null_sd,
               p=r.p_lower, floor_down=floor, floor_up=np.nan, passed=r.L < -floor)
    # A382 kept the matched quantile only; the label quantile gives the SD
    for _, r in pd.read_csv(ROOT / "A382_disease_loudness/output/tests.csv").iterrows():
        yield dict(source="A382", route="body-wide loss (GTEx, all deaths)", contrast=r.condition, unit="all organs",
                   axis="volume", change=r.Q, sd=-r.label_q05 / norm.ppf(0.95), p=r.p_label, p_adj=r.p_holm,
                   floor_down=-r.matched_q05, floor_up=np.nan, passed=r.pct_matched < 5 and r.pct_responsive < 5)


def main():
    t = pd.DataFrame([*two_groups(), *lesions(), *older()])
    t["margin"] = t.axis.map(MARGIN)
    t["floor"] = np.where(t.change < 0, t.floor_down, t.floor_up)
    t["chance_with_check"] = norm.cdf((t.margin - np.maximum(t.floor, Z95 * t.sd)) / t.sd)
    t["chance_label_only"] = norm.cdf((t.margin - Z95 * t.sd) / t.sd)
    t["detected"] = t.p < 0.05
    t["label"] = np.select(
        [~t.detected, t.passed, np.isposinf(t.floor) & t.route.eq("lesion (compass)"), t.floor.isna(), t.floor > t.margin],
        ["not detected", "passed", "never tested", "cannot be audited", "not decided"], "set aside rightly")
    volume = t.axis == "volume"
    t["amplitude"], t["amplitude_floor"] = (np.where(volume, np.exp(x / 2), np.nan)
                                            for x in (t.change, np.sign(t.change) * t.floor))
    t.to_csv(OUT / "readings.csv", index=False)
    flagged = t[t.detected & ~t.passed].sort_values(["axis", "label", "p"])
    flagged.to_csv(OUT / "flagged.csv", index=False)
    finite = t[np.isfinite(t.floor)]
    s = finite.groupby(["route", "axis"]).agg(readings=("floor", "size"), floor_above_margin=("floor", lambda x: float(
        (x > finite.loc[x.index, "margin"]).mean())), chance_label_only=("chance_label_only", "median"),
        chance_with_check=("chance_with_check", "median"))
    s.to_csv(OUT / "summary.csv")
    show = ["source", "contrast", "unit", "axis", "change", "amplitude", "amplitude_floor", "floor", "p", "p_adj", "label"]
    with pd.option_context("display.width", 250, "display.max_rows", 200, "display.max_columns", 20,
                           "display.float_format", "{:.3g}".format):
        print(t.groupby(["route", "axis", "label"]).size().unstack(fill_value=0), s, flagged[show].to_string(index=False), sep="\n\n")


if __name__ == "__main__":
    main()
