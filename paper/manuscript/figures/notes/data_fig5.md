# Data map for Figure 5 (written 2026-12-23 for the main session)

Paths relative to `paper/` unless absolute. Everything below was run: `manuscript/figures/fig5_conditions.py` (writes
`figures/data/fig5_conditions.csv` and `fig5_a558_body.csv`) and `fig5_probe2.py` (writes `data/fig5_organs_both_arms.csv`).
Python: sccc env. GTEx: only aggregates in these files (no donor rows).
Sign: clocksync offsets > 0 = advanced (peaks earlier); the figure shows peak time, so negate (`offset_diff_h` case minus control).

## 1. Per condition: the four axes (tidy table `figures/data/fig5_conditions.csv`: condition, axis, estimate, lo90, hi90, margin, verdict, source)
Coupling d* and offset: A558 own-group-baseline reruns in `exploratory/A558_group_baselines/output/matched/<a164|a233_*|a235_*|a231|a208|a546>/`
(files `score_pooled.csv` / `a164_tests.csv` / `a546/score/tests.csv` / `a208/pooled.csv`). Row filter `set=="pooled"`.
Margins: d* +-0.15, offset +-1 h, volume +-10 %, arrangement vs brain-death 0.621.

| condition | d* (90 %) | offset h (90 %) | volume ratio (90 %) | arrangement D_rho (upper 90 %) |
|---|---|---|---|---|
| T2D | +0.018 (-0.022, 0.058) | +0.067 (-0.235, 0.369) | 0.979 (0.943, 1.011) | 0.160 (0.430) |
| obesity | +0.011 (-0.074, 0.095) | +0.155 (-0.218, 0.529) | 0.975 (0.965, 1.039) | 0.218 (0.441) |
| obesity, no ventilated/T2D (A546) | +0.007 (-0.067, 0.082) | - | - | - |
| hypertension | +0.003 (-0.018, 0.023) | +0.121 (-0.027, 0.270) | 1.007 (0.981, 1.039) | -0.010 (0.222) |
| ischaemic heart disease | +0.010 (-0.018, 0.037) | +0.049 (-0.191, 0.290) | 0.968 (0.922, 0.991) | -0.041 (0.231) |
| COPD | -0.019 (-0.046, 0.008) | +0.070 (-0.092, 0.233) | 0.958 (0.892, 0.964) not decided | 0.180 (0.525) |
| smoking | +0.006 (-0.017, 0.028) | -0.010 (-0.140, 0.120) | 0.999 (0.958, 1.019) | 0.064 (0.228) |
| depression | +0.014 (-0.023, 0.051) | +0.211 (-0.145, 0.567) | 0.936 (0.875, 0.969) not decided | 0.094 (0.443) |
| ageing | +0.005 (-0.026, 0.036) | -0.047 (-0.299, 0.205) | 1.038 (0.995, 1.083) | not scored (A379 has no age row) |
| sex | +0.022 (-0.004, 0.048) | +0.049 (-0.097, 0.196) | not scored | not scored |
| brain death | +0.028 (-0.024, 0.080) [A558 body, vs ventilated] | (joint offsets not significant after Holm) | Q* +0.046 (-0.135, 0.181), margin 0.357, equivalent (A335) | D_rho 0.621, p 0.0045; null q95 0.399 (A558 `output/order_a317.csv`, row `group`) |

Disagreements / caveats: (a) arrangement (A379) and volume (A382, A373) have NO A558 own-baseline rerun; coupling and offset do. (b) A233 bodywide vs
module: I used `bodywide` (module for T2D/obesity from A164/A235 metabolic organs). COPD module d* is +0.138 (-0.011, 0.288), not equivalent: the organ-specific
read is not decided. (c) Obesity: A164 module d* here is +0.011, the storyline's RIN-rematched lean (-0.122, A450) is in `A450*`
(no A450 output folder under exploratory/; the RIN-rematched rerun may sit in A558 `after/gtex_obese_auto` or `gtex_obese_cal02`, not checked) and A546 body-wide +0.007; use A546 for the "lean disappears" story.
(d) Depression and COPD volume are "not decided" (A382 `p_holm`), kept as such. (e) Storyline says depression the widest d*: here -0.02..0.05 became (-0.023, 0.051): fine.

## 2. Compass "own-baseline" body readouts for 14 designs (`figures/data/fig5_a558_body.csv`; source `exploratory/A558_group_baselines/output/after/<design>/details/body.csv`)
Rows `shared rhythm`, `own noise`, `coupling (d*)` (log scale for rhythm/noise; columns estimate, lo, hi, mde, call). Key values:
- slow death: shared -1.252 (-1.635, -0.868) call down; own noise +0.022 (-0.133, 0.177) equivalent; d* -0.003 equivalent.
- intensive care: shared -0.657 (-1.004, -0.310) descriptive (timed amplitude down: -3.53, `body amplitude (timed)` row, p 0.001, Holm 0.004); own noise +0.101 (-0.078, 0.279) equivalent; d* -0.024 (-0.078, 0.030).
- brain death vs ventilated: shared -0.232 (-0.566, 0.101) not read; own noise -0.114 equivalent; d* +0.028; `order vs fast (D_rho)` 0.810 descriptive p 0.139.
- T2D shared -0.092 (not read), obesity -0.112 (equivalent), htn +0.039, ihd -0.135, COPD -0.144, smoking -0.023, depression -0.462 (-0.933, 0.008) undecided, ageing +0.125 undecided.
- Crohn's vs healthy: d* +0.005 (-0.041, 0.052) equivalent; own noise +0.311 "moves with gene sets"; inflamed vs non-inflamed (TAURUS) d* +0.027 (0.004, 0.050) equivalent; atopic dermatitis d* -0.088 undecided.
- `offsets (joint)` is a summed statistic (not hours); its `call` is the verdict ("not detected" for all chronic designs; "not significant after Holm" for obesity, htn, brain death).

## 3. Per-organ needles, both arms (`figures/data/fig5_organs_both_arms.csv`; from `.../after/<design>/details/comparison.csv`)
Columns: compartment, donors_control/case, c_control, c_case, V_control, V_case, log_V_ratio (case/control), log_z2_ratio, log_psi_ratio (own noise),
offset_diff_h (+lo/hi), d_star (+lo/hi), manifestation. Designs: gtex_t2d, gtex_obese, gtex_htn, gtex_ihd, gtex_copd, gtex_smoking, gtex_depression, age,
crohn_all, taurus_groups, skin_ad, slow_deaths, intensive_care, brain_death.
CAVEAT: `c_control, c_case, V_control, V_case` are filled only for the unmatched designs (T2D, obesity, htn, ihd, COPD, smoking, depression, Crohn, AD);
for the matched ones (age, slow deaths, intensive care, brain death, TAURUS) they are NaN. There draw the case needle RELATIVE to the control (control ghost at
length 1 and phase 0; case length exp(log_V_ratio) or exp(log_z2_ratio/2), phase = -offset_diff_h), arc = d_star added to the pooled coupling in `<design>/reading.csv` (column `coupling`).
Median over organs (per design): T2D c 0.581 -> 0.519, V ratio +0.008, offset +0.001 h; htn c 0.572 -> 0.599, offset -0.099 h; COPD c 0.508 -> 0.528;
intensive care log V ratio -0.665, brain death -0.249, slow death -1.134 (units of the volume log ratio per organ).
Outlier worth knowing: intensive care, Brain - Cortex: amplitude x0.16, shifted -3.6 h (the only organ called; flagged "call lost without PER1, PER2, NR1D1").

## 4. Slow deaths and intensive care
- A554 `exploratory/A554_slow_deaths/output/estimates.csv` row 0: shared rhythm slow -1.042 (-1.310, -0.774), ICU -0.849 (-1.144, -0.555), both against sudden; own noise (`g_slow`) -0.021 (-0.246, 0.205); `own_noise_stays` 0.500 (0.260, 0.741) = g - a/2; slow minus ICU -0.193 (-0.594, 0.209). Rows for no-COPD, matched, hospital inpatients, core loop in the same file.
- `A554.../alignment.csv` (R of internal time to hour of death): sudden 0.630 (235), intermediate 0.331 (45), slow 0.182 (98), intensive care 0.167 (74). A27 `results/figure_3/output/cues_lost/walltime_hosts.csv`: fast 0.631 (244), ventilator 0.142 (380), hardy3 0.253 (51), hardy4 0.156 (106). A314 `exploratory/A314_vent_walltime/output/groups.csv`: living brain 0.158 (79, p 0.142, null q95 0.198), organ donors 0.174 (301), equal-n 0.180.
  Storyline says slow deaths 0.16 (106, A27) and ICU 0.14 (380 ventilated); A554's own alignment is 0.182 (98) / 0.167 (74): different donor sets (both exist).
  Scatter of the four groups: x = R (alignment), y = shared rhythm change (A554 a_slow, a_icu; intermediate `a_intermediate` in estimates.csv; sudden = 0). Own noise beside it: `g_slow`, and ICU own noise from A412/A549 (`exploratory/A412_icu_own_noise/output/score_kappa.csv`; A549 -0.27 (-0.74, 0.19)).
- Days on the ventilator (A547) `exploratory/A547_icu_time_constant/output/estimates.csv`: rate -0.032 per day (-0.089, 0.009); core rate_core -0.011 (-0.062, 0.030); step at day 0 -0.406 (-0.795, -0.170) (extrapolation); rate organ donors -0.045 (-0.101, -0.002; n 288), living brain -0.009 (-0.134, 0.058; n 73). NO binned per-day table exists (only fitted slopes; `organs.csv` has per-organ log S at day 0 / fast). A line plot of the shared rhythm against days needs a new aggregate (the underlying per-donor values are GTEx controlled): not available as a figure input.
- Volume Q* vs matched/responsive (inset): A315 `exploratory/A315_braindeath_gain/output/descriptive.csv` (fast vs post-mortem Q* +0.404, 100th percentile of matched), A335 `.../A335_review_batch/output/equivalence.csv` (brain death Q* +0.046; margin 0.357).

## 5. Organ pair phases (aggregates, 65 pairs of 12 body tissues)
- `presentation/output/pair_phases/pairs.csv` (from `presentation/scripts/pair_phases_compute.py`): tissue_a, tissue_b, fast, ventilated, brain_death (+ _lo/_hi 95 % bootstrap, _n). Phase difference [h], + = a peaks later. Pearson fast-ventilated 0.681, fast-brain death 0.085 (ventilated-brain death 0.377).
- Arrangement rho: `exploratory/A293_organisation_levels/output/part1/groups.csv`: slow 0.784 (103; matched q95 0.129, responsive q95 0.440), ventilated 0.690 (79; 0.108, 0.318), Hardy 3 0.624, organ donors 0.161 (79; 0.071, 0.254).
- D_rho null: `exploratory/A317_braindeath_confirm/output/sets.csv` (family matched/responsive, 200 each: matched mean 0.019 sd 0.042 max 0.196; responsive mean 0.033 sd 0.069 max 0.290); observed D_rho 0.621; `A558.../order_a317.csv`: pooled baselines null q95 0.372 p 0.0025, group baselines null q95 0.399 p 0.0045. Tests: `A317.../tests.csv` H317.1 pass (matched q95 0.092, responsive 0.152).
- Robustness values: core 0.465 / adjusted 0.584 (`a318_tests.csv`), leave-one-tissue-out `posthoc_loto.csv`.
- Compass version (descriptive): `A558.../after/brain_death/details/body.csv` row `order vs fast (D_rho)`: 0.810 corrected (raw 0.755), p 0.139.

## 6. Psoriasis and other lesions
- Per series offsets: `exploratory/A347_inflamed_skin/output/score/per_series.csv` (disease, readout `14`/`core`, series, n_pairs, weight, offset_h; psoriasis 9 series, atopic 8; negate for "later"). No per-series interval stored: use the pooled placebo SD in `score/families.csv` (family == matched; columns clock_offset_h, clock_placebo_sd_h, q): psoriasis 14 genes -1.507 h (sd 0.198), core -0.958 (sd 0.155), q ~0; atopic 14 -0.256, core -0.205 (q 0.114/0.128). Per-series SE could be taken as 1/sqrt(weight) (weight = 1/se^2 of the variance ratio r, not of the offset: do not use as an hour interval).
- Held out (A451) `.../a451/score/per_series.csv` (6 series: GSE13355 +0.29, GSE137218 -1.70, GSE153007 -0.10 ... 14 genes median -1.16, core -0.56) and `families.csv`: pooled core -0.907 h (placebo sd 0.323, q 0.005), 14 genes -0.925 (sd 0.388, q 0.051).
- Blind (A183) `exploratory/A336_two_readouts/output/part1/a183.csv` row A183_H183.1: 14 genes -1.453, core -1.002 h (at the line, q 0.049); `exploratory/A183_skin_gse154200/output/h183_1_paired_cohorts.csv` per batch offsets (cohort 1: -1.41 h, 20 pairs; cohort 2: -1.78, 25 ...).
- New cohort (A623, PSORT, E-MTAB-14509) `exploratory/A623_delay_replication/output/delay.csv` (patients, biopsies [both sets, discovery 81, replication 57], genes [14, 13 = without NR1D1, core], later_h, lo90, hi90): both sets 14 genes +1.387 h (1.076, 1.696), core +1.087 (0.736, 1.425). Sign: + = lesion LATER (opposite to the files above). Bootstrap over patients.
- Difference psoriasis - atopic: `score/difference.csv` (14 genes D -1.251 h (-1.613, -0.920); core -0.753 (-1.166, -0.368); columns D_h, D_lo90, D_hi90; clocksync sign).
- Other lesions A542 `exploratory/A542_other_skin_lesions/output/score/main.csv` (group, readout, n_series, n_pairs, offset_h, lo90, hi90, mde_h, q_*): seven other skin diseases pooled core -0.012 h (-0.367, 0.352; 13 series, 191 pairs; MDE 0.512); 14 genes -0.386 (-0.801, 0.006); hidradenitis core +0.356 (-0.095, 0.941; 5 series, 83 pairs), 14 genes +0.004; `differences.csv`: psoriasis minus hidradenitis core -1.317 (-1.989, -0.819); psoriasis 465 pairs core -0.961 (-1.253, -0.725). Per other disease also in main.csv (acne, vitiligo, lupus ...: 1-2 series each, wide intervals).
- A254 non-skin lesions `exploratory/A254_paired_lesions/output/score_pooled.csv` (pooled +0.014 h, 184 persons, null sd 0.275, MDE 0.686) and `score_datasets.csv` (periodontitis GSE16134 -0.15 (-0.66, 0.47) ... per dataset: dataset, pairs, offset_h, lo90, hi90). Sign there is clocksync (>0 advanced).
- Gut: `exploratory/A479_disease_scan/output/gut_pool_series.csv` (series, n, core, core_se, off [14 genes], off_se): GSE107499 12 pairs -2.05/-2.92, GSE179285 47 -0.65/-0.22, GSE193677 454 +0.41/-0.22, GSE66407 50 -0.23/-0.82 (clocksync sign; pooled core -0.16 h (-0.48, +0.16), 14 genes -0.32 (-0.67, +0.02), 563 pairs, per storyline; the pooled file: `output/report.csv` rows with target gut pooled, not extracted here).
- Treatment A541 `exploratory/A541_psoriasis_treatment/output/score` (not opened; responders +0.235 h, non-responders -1.00 h).

## 7. Underlying samples for phase rings (lesion vs uninvolved skin; public)
Loader that ran (about 1 min, 1 thread):
```python
sys.path[:0] = ["paper", "paper/exploratory/A347_inflamed_skin/scripts", "paper/exploratory/A336_two_readouts/scripts", "paper/common/datasets/_bulk_common"]
import a347 as A; b = A.builder(); s, u = b.build()        # s: one row per biopsy; columns unit, condition (lesional / nonlesional), series, disease, value_type, depth, ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP RORA TEF CIART
```
1568 biopsies, 17 series. Psoriasis (patients per series; each has both conditions): GSE117468 124 (log2 intensity), GSE30999 81, GSE201827 65, GSE197056 37 (counts), GSE252029 37, GSE136757 30, GSE268958 35 (counts), GSE121212 27 (counts), GSE85034 29. Atopic: GSE157194 54 (counts), GSE99802 53, GSE130588 42, GSE277961 42 (counts), GSE133477 40, GSE133385 30, GSE121212 21, GSE140684 21, GSE58558 16. Counts series have `depth`
(use `rings.log_fractions`), the rest are log2 intensities. Held-out psoriasis series (A451): `common/datasets/skin_paired_heldout` (builder via `a451.builder()`), not loaded here.
Ring recipe for the figure: per patient the phase of the UNINVOLVED sample from the 14 genes (`rings.leave_one_out` with `phase=`... or compute the uninvolved sample's angle with the leave-one-out lstsq and give the same angle to that patient's lesional sample), z-scored genes, bins of that phase, one ring per condition; the rotation is the lesion's delay.
Note `rings.leave_one_out(phase=...)` takes a per-sample phase: pass the uninvolved phase for both of a patient's samples (stack lesional + uninvolved rows, repeat the phase).
Per-patient values of public skin series are fine to show; GTEx is not.

## 8. Not available / needs care
- Per-day shared rhythm on the ventilator (no binned table), arrangement and volume for ageing/sex, A558 own-baseline arrangement/volume for chronic disease (A379/A382 are pre-A558), per-series intervals in hours for psoriasis (only placebo SD of the pooled), and per-arm c/V for matched designs.
