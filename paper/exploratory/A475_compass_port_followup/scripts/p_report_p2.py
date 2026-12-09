"""Assemble output/report_p2.csv, regression_p2.csv, friction_new_p2.csv from the compass output tables (no typed numbers)."""
from pathlib import Path

import pandas as pd

O = Path(__file__).resolve().parents[1] / "output"
A = Path(__file__).resolve().parents[2]
R, G = [], []
ver = "clocksync 44e5935 + uncommitted compass.py/utils.py (rows 5.1, 5.2, 5.3b); 176c3b9 + untracked utils.py (2.3 kidney)"

# 5.1
r = pd.read_csv(O / "p51_tumour_fibroblast/reading.csv", index_col=0).loc["tumour:fibroblast"]
old = pd.read_csv(A / "A387_tumour_full_model/output/score/part2_tests.csv").assign(readout=lambda d: d.readout.astype(str)).query("kind=='fibroblast' and readout=='14'").iloc[0]
ok = (r.coupling_lo <= old.coupling_hi90) and (r.coupling_hi >= old.coupling_lo90) and abs(r.coupling - 0.4388) <= 0.15
R.append(dict(row="5.1", readout="tumour fibroblast coupling c", old=old.coupling, compass=r.coupling, lo=r.coupling_lo,
              hi=r.coupling_hi, interval="compass 95 %% (50 bootstraps, fast); old 90 %% %.3f-%.3f" % (old.coupling_lo90, old.coupling_hi90),
              call="shares a clock-shaped time with the host (gene sets not read)", agrees="yes" if ok else "no", cause="",
              note=f"n {int(r.n)} (old {int(old.n)}); gene_sets=False: the 34 A227 tables hold the 14 clock genes only; 37 strata; {ver}; old file part2_tests.csv"))
# 5.2
t = pd.read_csv(O / "p52_per_cancer_13.csv")
s = pd.read_csv(O / "p52_pool_13/shared.csv")
import numpy as np
from clocksync.pool import _combine
c = _combine([dict(est=x.pairing_z, z=x.pairing_z, n=x.n_donors, q=x.gene_set_q95) for _, x in s.iterrows()], sign_free=True)
R.append(dict(row="5.2", readout="gate pairing z pooled over 13 cancers (cs.pool, Stouffer, weights sqrt n)", old=2.931, compass=c["Z"], lo=np.nan, hi=np.nan,
              interval="none (cs.pool gives Z, p, gene-set threshold %.2f)" % c["gene_set_threshold"],
              call="not clock-specific (pooled Z below the pooled gene-set threshold)", agrees="no",
              cause="design: statistic differs (compass gate pairing z vs max of matched and responsive q95; old class-pairing z vs 200 matched sets)",
              note=f"pooled p {c['p']:.2g} so Z excludes 0; per cancer beyond both families {int(t.beats_both.sum())} of {len(t)} (rule >= 7); beyond matched only {int((t.pairing_z > t.matched_q95).sum())}, responsive only {int((t.pairing_z > t.responsive_q95).sum())}; with BLCA (gate failed) 5 of 14; old pooled 2.931 (2.016-3.846) per_readout.csv P2_stroma_P401, ledger 3.00; {ver}"))
# 5.3b
P = pd.read_csv(O / "p53b_pooled.csv")
reg = dict(fibroblast=.806, endothelial=.696, mural=.685, myeloid=.277, cancer_cells=.432, T_NK=.071, B_plasma=.029)
for _, x in P.iterrows():
    okc = abs(x.C_new - reg[x.unit]) <= 0.10
    ex = x.unit == "T_NK"
    R.append(dict(row="5.3b", readout=f"pooled pattern C {x.unit}", old=reg[x.unit], compass=x.C_new, lo=np.nan, hi=np.nan, interval="none (patient-weighted mean of per-cancer C)",
                  call=f"{int(x.beats_new)} of {int(x.cancers_new)} cancers clock-shaped and above both gene-set families (old matrix {int(x.beats_old)})",
                  agrees=("no" if ex and x.beats_new > 0 else "yes" if okc else "no") if ex else ("yes" if okc else "no"),
                  cause="power/companion draw: compass gene-set q95 lower than old in COAD (C 0.407 vs matched 0.336, responsive 0.329; old 0.426, 0.430)" if ex and x.beats_new > 0 else "",
                  note=f"C rule +-0.10 passes: {okc}; max per-cancer |dC| {x.max_abs_dC:.3f}; old pooled (tests.csv) {x.C_old_pooled:.3f}; {ver}"))
# 2.3
S = pd.read_csv(O / "p23_sd.csv")
for _, x in S.iterrows():
    okc = abs(x["diff"]) <= 0.30
    R.append(dict(row="2.3", readout=f"circular SD of type offsets, {x.organ}", old=x.sd_old, compass=x.sd_new_old_types, lo=np.nan, hi=np.nan, interval="none",
                  call=f"{int(x.types_in_compass)} of {int(x.types_old)} old types read; anchors auto: {int(x.anchors)}", agrees="yes" if okc else "no", cause="",
                  note=f"+-0.30 h; companions not ported; {ver}"))
if "liver" not in set(S.organ):  # first run crashed in template_free (fixed in clocksync, friction row)
    R.append(dict(row="2.3", readout="circular SD of type offsets, liver", old=0.93, compass=np.nan, lo=np.nan, hi=np.nan, interval="none",
                  call="compass crashed (LinAlgError: Singular matrix in template_free)", agrees="not testable", cause="pipeline (compass error)",
                  note=f"table 241 rows, 79 donors, 8 types, 25 strata; log paper/results/logs/p_23_type_offsets.log; {ver}"))
Rd = pd.DataFrame(R)
Rd.to_csv(O / "report_p2.csv", index=False)

reg_rows = [
    dict(row="5.1", inputs="A387 cohort_table over A227 cohort_list (34 cohorts, 14 clock genes; paper/exploratory/A387_tumour_full_model/scripts/a387.py)",
         call='cs.compass(T, donor="donor", compartment="compartment", stratum="stratum", anchors=[normal fibroblast, endothelial, mural], sampling="hospital hours", gene_sets=False, mode="fast", seed=0)',
         readout="reading.csv tumour:fibroblast coupling", expected=float(r.coupling), tolerance="point within 0.439 +- 0.15 and interval overlaps 0.335-0.587"),
]
for _, x in S.iterrows():
    reg_rows.append(dict(row="2.3", inputs=f"a429_celltype_map/pseudobulk_{x.organ}.parquet, A429 table() filter (>=10 donors per type, donors with >=2 rows)",
                         call=f'cs.compass(pb, donor="donor", compartment="compartment", stratum="stratum", tissue="{x.organ}", anchors="auto", sampling="hospital hours", mode="fast", seed=0)',
                         readout="reading.csv offset_h, circular SD (wrapped, ddof 1) over the A437 types", expected=float(x.sd_new_old_types), tolerance="old +- 0.30 h"))
for _, x in P.iterrows():
    if x.unit != "T_NK":
        reg_rows.append(dict(row="5.3b", inputs="A447 caches (A441 fib/mal, A447 others), per cancer, strata; anchors tumour fibroblast/endothelial/mural >= 5 patients",
                             call='cs.compass(T, donor, compartment, stratum="stratum", anchors=[...], sampling="hospital hours", mode="fast", seed=0)',
                             readout=f"pattern.csv C, {x.unit}, patient-weighted mean over cancers with >= 10 patients", expected=float(x.C_new), tolerance="registered old +- 0.10"))
pd.DataFrame(reg_rows).to_csv(O / "regression_p2.csv", index=False)

F = [
 ("5.1", "input", "design limit", "A387's 34 tables hold only the 14 clock genes, so compass cannot draw companion gene sets (gene_sets=False needed; a call without it stops at 'no call is made'). The genome-wide A441 caches exist for 5.3b but not for the A227 cohorts."),
 ("5.2", "pool", "design limit", "cs.pool needs Compass objects (r.pattern, r.shared['gate'], ...); saved csv tables cannot be pooled without stubs. A cs.pool.from_dir (or Compass.load) would let users pool saved runs."),
 ("5.2", "pool", "confusing output", "pooled_shared 'z' is the Stouffer of the within-cancer gate pairing z (35 in BRCA), not a z against gene sets; the pooled threshold (47.7) is a weighted sum of q95s and exceeds the pooled Z although 10 of 13 cancers beat the matched family: a pooled 'not clock-specific' reads oddly."),
 ("2.3 liver", "stage 3 template_free", "error", "numpy LinAlgError: Singular matrix at _core/study.py:363 (np.linalg.solve(fc.T @ fc, ...)) on 241 rows, 79 donors, 8 types, 25 strata, anchors auto. No message naming the cause; template_free should fail soft per compartment."),
 ("2.3 lung", "all", "slow stage", "28 types x 237 donors (1845 rows, 5.4k genes), n_jobs=1: 30 min; heart 13 min; colon 3 min; kidney 7 min (shared machine)."),
 ("5.3b", "gene sets", "confusing output", "pattern.csv beats_gene_sets is the only column whose meaning differs from the old clock_specific (compass also requires BH clock-shape p); companion q95 differs from the A447 draws (COAD T/NK 0.336/0.329 vs 0.426/0.430), flipping one cancer."),
 ("all", "version", "unclear message", "clocksync HEAD moved 44e5935 -> 176c3b9 during the runs; compass.py was uncommitted at the first runs. Warnings 'only 5 responsive genes for sets of 14' and a divide-by-zero RuntimeWarning (stages.py:421) print in every organ run."),
]
pd.DataFrame(F, columns=["example", "stage", "kind", "note"]).to_csv(O / "friction_new_p2.csv", index=False)
print(Rd.drop(columns=["note"]).round(3).to_string())
