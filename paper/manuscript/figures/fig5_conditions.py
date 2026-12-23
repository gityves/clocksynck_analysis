"""Aggregate table of the Figure 5 conditions (coupling d*, offset, arrangement, volume), read from scored outputs.
Writes data/fig5_conditions.csv (one row per condition x axis; GTEx aggregates only). Run: python fig5_conditions.py"""
from pathlib import Path
import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[2]
E = P / "exploratory"
M = E / "A558_group_baselines/output/matched"
AF = E / "A558_group_baselines/output/after"
rows = []


def add(cond, axis, est, lo, hi, margin, verdict, src, note=""):
    rows.append(dict(condition=cond, axis=axis, estimate=est, lo90=lo, hi90=hi, margin=margin, verdict=verdict,
                     source=src, note=note))


def pooled(path, cond, **sel):
    d = pd.read_csv(M / path)
    if "set" in d:
        d = d[d.set == "pooled"]
    for k, v in sel.items():
        d = d[d[k] == v]
    return d


# coupling d* and offset: A558 matched (own group baselines)
def from233(f, cond, design, selection):
    d = pd.read_csv(M / f"{f}/score_pooled.csv")
    d = d[(d.set == "pooled") & (d.design == design) & (d.selection == selection)]
    for ro, ax in (("d_star", "coupling d*"), ("offset_h", "offset [h]")):
        r = d[d.readout == ro].iloc[0]
        add(cond, ax, r.estimate, r.lo90, r.hi90, r.bound, "equivalent" if r.equivalent else "not equivalent",
            f"A558 matched/{f}/score_pooled.csv ({selection})")

a164 = pd.read_csv(M / "a164/a164_tests.csv")
a164 = a164[(a164.set == "pooled") & (a164.statistic == "module")].set_index("design")
for cond, k in (("T2D", "t2d"), ("obesity", "obese")):
    r = a164.loc[k]
    add(cond, "coupling d*", r.D, r.lo90, r.hi90, 0.15, "equivalent" if (r.lo90 > -.15 and r.hi90 < .15) else "not decided",
        "A558 matched/a164/a164_tests.csv (module; obesity superseded by A546)")
for cond, f, k in (("T2D", "a235_t2d", "t2d"), ("obesity", "a235_obese", "obese")):
    d = pd.read_csv(M / f"{f}/score_pooled.csv"); d = d[(d.set == "pooled") & (d.readout == "offset_h")].iloc[0]
    add(cond, "offset [h]", d.estimate, d.lo90, d.hi90, d.bound, "equivalent" if d.equivalent else "not equivalent",
        f"A558 matched/{f}/score_pooled.csv (metabolic organs)")
t = pd.read_csv(M / "a546/score/tests.csv"); t = t[(t.design == "obese") & (t.selection == "bodywide")].iloc[0]
add("obesity, no vent/T2D", "coupling d*", t.estimate, t.lo90, t.hi90, 0.15, "equivalent" if t.equivalent else "not decided",
    "A558 matched/a546/score/tests.csv (bodywide)")
for cond, f, k, sel in (("hypertension", "a233_htn", "htn", "bodywide"), ("ischaemic heart disease", "a233_ihd", "ihd", "bodywide"),
                        ("COPD", "a233_copd", "copd", "bodywide"), ("smoking", "a233_smoking", "smoking", "bodywide"),
                        ("depression", "a233_depression", "depression", "bodywide")):
    from233(f, cond, k, sel)
for ro, ax in (("d_star", "coupling d*"), ("offset_h", "offset [h]")):
    d = pd.read_csv(M / "a231/score_pooled.csv"); d = d[(d.set == "pooled") & (d.readout == ro)].iloc[0]
    add("ageing", ax, d.estimate, d.lo90, d.hi90, d.bound, "equivalent" if d.equivalent else "no", "A558 matched/a231/score_pooled.csv")
d = pd.read_csv(M / "a208/pooled.csv"); d = d[d.set == "pooled"]
for (_, r), ax in zip(d.iterrows(), ("coupling d*", "offset [h]")):
    add("sex", ax, r.estimate, r.lo90, r.hi90, r.bound, "equivalent" if r.equivalent else "no", "A558 matched/a208/pooled.csv", r.statistic)
# arrangement: A379 (before own baselines) and the brain-death test
a = pd.read_csv(E / "A379_disease_arrangement/output/tests.csv").set_index("condition")
for cond, k in (("T2D", "t2d"), ("obesity", "obese"), ("hypertension", "htn"), ("ischaemic heart disease", "ihd"),
                ("COPD", "copd"), ("depression", "depression"), ("smoking", "smoking")):
    r = a.loc[k]
    add(cond, "arrangement D_rho", r.D_rho, np.nan, r.upper_90, 0.621, "bound below brain-death value" if r.upper_90 < .621 else "not excluded",
        "A379 tests.csv (no A558 rerun)", f"upper_90 is the 90% upper bound; matched_q95 {r.matched_q95:.3f}")
o = pd.read_csv(E / "A558_group_baselines/output/order_a317.csv").set_index("baselines").loc["group"]
add("brain death", "arrangement D_rho", o.D_rho, np.nan, np.nan, o.null_q95, "changed (p labels %.4f)" % o.p_labels,
    "A558 output/order_a317.csv (group baselines)", f"null q95 {o.null_q95:.3f}; 298 organ donors vs 79 ventilated, 65 pairs")
# volume: A382 (clock volume ratio) and A373 ageing
v = pd.read_csv(E / "A382_disease_loudness/output/tests.csv").set_index("condition")
for cond, k in (("T2D", "t2d"), ("obesity", "obese"), ("hypertension", "htn"), ("ischaemic heart disease", "ihd"),
                ("COPD", "copd"), ("depression", "depression"), ("smoking", "smoking")):
    r = v.loc[k]
    add(cond, "volume ratio", r.amp_ratio, r.amp_lo90, r.amp_hi90, 0.1, "equivalent" if (r.amp_lo90 > .9 and r.amp_hi90 < 1.1) else "not decided",
        "A382 tests.csv (no A558 rerun)", "margin +-10 %")
r = pd.read_csv(E / "A373_age_loudness/output/tests.csv").iloc[0]
add("ageing", "volume ratio", r.amp_ratio, r.amp_ratio_lo90, r.amp_ratio_hi90, 0.1, "equivalent", "A373 tests.csv (14 genes)")
r = pd.read_csv(E / "A335_review_batch/output/equivalence.csv").query("gene_set == '14 genes' and donors == 'pooled'").iloc[0]
add("brain death", "volume Q*", r.Q_star, r.lo90, r.hi90, r.margin, "equivalent", "A335 equivalence.csv", "Q* units, margin +-0.357")
# A558 own-baseline body readouts (shared rhythm, own noise, coupling, offsets) per design
names = {"gtex_t2d": "T2D", "gtex_obese": "obesity", "gtex_htn": "hypertension", "gtex_ihd": "ischaemic heart disease",
         "gtex_copd": "COPD", "gtex_smoking": "smoking", "gtex_depression": "depression", "age": "ageing",
         "crohn_all": "Crohn's (vs healthy)", "taurus_groups": "inflamed vs non-inflamed gut (TAURUS)", "skin_ad": "atopic dermatitis (A558)",
         "slow_deaths": "slow death", "intensive_care": "intensive care", "brain_death": "brain death"}
body = []
for k, nm in names.items():
    b = pd.read_csv(AF / k / "details/body.csv", index_col=0)
    for ax in ("shared rhythm", "own noise", "coupling (d*)", "offsets (joint)", "order vs fast (D_rho)"):
        if ax in b.index:
            r = b.loc[ax]
            body.append(dict(condition=nm, design=k, axis=ax, estimate=r.estimate, lo=r.lo, hi=r.hi, mde=r.mde, call=r.call,
                             p=r.p if pd.notna(r.p) else r.p_descriptive))
pd.DataFrame(body).to_csv(Path(__file__).parent / "data/fig5_a558_body.csv", index=False)
pd.DataFrame(rows).to_csv(Path(__file__).parent / "data/fig5_conditions.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 60)
print(pd.DataFrame(rows).drop(columns=["source", "note"]).round(3).to_string())
print(pd.DataFrame(body).round(3).to_string())
