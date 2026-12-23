# Data map for Figure 1 (written 2026-12-23 ~01:20; every loader below was run; paths relative to `paper/`)

Aggregates already written by `manuscript/figures/fig1_data.py` (rerun: `PYTHONPATH=. $(conda info --base)/envs/sccc/bin/python fig1_data.py`
in `paper/manuscript/figures`, 1 thread, ~1 min) into `manuscript/figures/data/`:
`fig1_gtex_offsets.csv`, `fig1_identity.csv`, `fig1_rotation_persons.csv`, `fig1_rotation_sets.csv`, `fig1_hour_of_death_sets.csv`,
`fig1_living_pairing_sets.csv` (the last one by a scratch script that calls `A285 placebo_a285.py` builders with `draw(None)`; see 4).
No GTEx per-donor value anywhere (tissue aggregates only).

**Sign convention.** Offsets in all GTEx files are the clocksync convention (> 0 = advanced = peaks earlier), centred on the circular mean
over tissues. To draw "later = clockwise" negate them (`gtex_organ_map.xy` does). Orderer maps are already in their best reflection.

## 1. Organ clock faces and method comparison (40 GTEx tissues, hospital hours 08-18 h and whole day)

- File: `manuscript/figures/data/fig1_gtex_offsets.csv` (from `exploratory/A123_working_hours/output/a123b/posthoc_reflect_maps.csv`,
  `.../posthoc_reflect.csv`, `.../output/organ_map.csv`). One row per method x design x tissue.
- Columns: `method` (clocksync, chiral, cofe_clock, cofe_genome, cyclops), `design` ("hospital hours (08-18 h)" = 111 donors, "whole day" = 244
  donors), `tissue`, `est_h` (method offset [h], best reflection), `truth_h` (recorded-time truth (i), centred [h]; identical across methods),
  `circ_r` (signed circular r as scored), `circ_r_best` (r in the best direction = what the slide drew), `log2_amp` (clocksync and CHIRAL in
  hospital hours only), `truth_log2_amp` (truth (i), 40 tissues).
- Loader run: `pd.read_csv("manuscript/figures/data/fig1_gtex_offsets.csv")`. Circular r printed (hospital hours / whole day): clocksync 0.945 /
  0.966, CHIRAL -0.165 (best direction 0.165) / 0.877, CoFE clock genes -0.417 (39 tissues) / 0.856, CoFE genome -0.283 / 0.139,
  CYCLOPS -0.296 / 0.115. (A123b `h123_4.csv`: paired bootstrap clocksync minus method, all Holm 0.0015.)
- Note: `circ_r` is negative for CHIRAL/CoFE/CYCLOPS in hospital hours, i.e. as scored their order is on average reversed; `circ_r_best` is
  the post hoc "best reflection" value (even reflected they are 0.17-0.42). The storyline quotes -0.417 to -0.165 (signed). Draw the best
  direction, quote the signed values in the caption, as the skill says.
- Missing: amplitudes for CoFE and CYCLOPS and for any method in the whole-day design (only `tests.csv` has `pearson_log2_amp` per method
  and design). They would need `compute_methods.assemble` on the `runs/*.pkl` (not run). Slide script for faces: `presentation/scripts/gtex_organ_map.py`.
- Per-tissue intervals for clocksync: `organ_map.csv` columns `est_offset_lo/hi`, `est_log2_amp_lo/hi` (hospital hours), `n_window_donors`.
- Truth (iii) (out-of-window donors, A123c): `exploratory/A123_working_hours/output/a123c/truth_iii.csv`; clocksync vs it r 0.679 [0.467, 0.839]
  (FAIL, registered 0.7), truth (i) vs (iii) r 0.821. S1 only.
- Samples behind it (controlled access, local only): `exploratory/A123_working_hours/scripts/compute_methods.py::load_clock_data`; do not draw donors.

## 2. Untimed against timed offsets (identity scatter)

File: `manuscript/figures/data/fig1_identity.csv` (columns `design, unit, untimed, timed`, plus where they exist `untimed_lo/hi`, `timed_lo/hi`,
`untimed_sd` (jackknife SD), `coupling`, `neural`). Loader printed:

| design | n | median abs(untimed - timed) | pearson | source |
|---|---|---|---|---|
| mouse colon cell types (C-DC, R-DC, both timed-rhythmic) | 43 pairs | 0.31 h | 0.994 | `exploratory/A273_pairwise_offset_truth/output/pairs.csv`, `tests.csv` (slope 1.005, 98 % within 1 h) |
| mouse aorta cell types (aligned) | 6 pairs | 0.30 h | 0.974 | `exploratory/A279_aorta_pairwise_truth/output/pairs.csv` (slope 1.04; Bmal1-KO arm: 3.80 h, slope -0.23 = the "no clock" contrast) |
| baboon tissues | 63 | 0.45 h | 0.908 | `results/figure_1/output/method/baboon_tissues.csv` (`offset_h` vs `timed_offset_h`; `coupling`, `neural`); no intervals; animals ordered within 0.39 h: `a36_stability.csv`; host-vs-ZT R 0.987: `baboon_readouts.csv` |
| living skin, dermis minus epidermis | 1 value | untimed -1.69 h [-2.07, -1.37] vs timed -2.14 h [-2.65, -1.59] | - | `results/figure_1/output/method/skin_truth_summary.csv` (row 0; 1000 bootstraps in `skin_truth_boot.csv`; 11 subjects, 77 units) |
| colon injury shift per cell type (R vs C) | 9 | 1.00 h | 0.988 | `results/figure_1/output/species/a21_r214_phase.csv` (with 500-bootstrap intervals; `_raw.csv` is the unanchored variant) |

- Skin layers is one pair per design (two layers): draw it as one point with both intervals. A342 (pairing in a second skin set): untimed
  +1.33 h [0.35, 2.46] vs timed +1.57 h [0.42, 2.95] (`exploratory/A342_skin_timed/output/score/pairing.csv`, row `main,all`; core loop
  +1.01 vs +1.19), and the pairing there is NOT clock-specific (`clock_specific` False): storyline already says so.
- DISAGREEMENT with the storyline: the "epithelial shift -8.95 h untimed (-10.87, -7.04) vs -9.03 h timed" (A21, RP line 624) is a mean over
  epithelial cell types; the CSVs hold per-type values: colonocyte -7.18 (untimed) vs -8.09 (timed), secretory -8.68 vs -9.62 (`a21_r214_phase.csv`;
  the `_raw.csv` variant -7.42 / -8.61). I did not find a file with -8.95 / -9.03; use the per-type rows or ask which file holds the mean.
- Colon cell-type pairs: `rhythmic` filter keeps pairs where both are timed-rhythmic; full list (132 pairs) has median error 0.84 h, slope 0.63.
- Samples: `A273 .../output/compartments.csv` (per compartment amplitude/offset), `A279 .../output/compartments.csv`.

## 3. Rotation of a person's clock state with the hours between two biopsies

- Per person (public data, GSE118280, adipose, 15 men, biopsies at 08:40, 12:20, 19:00): `manuscript/figures/data/fig1_rotation_persons.csv`
  (60 rows = 30 persons x visits... 30 units x 2 later biopsies; `elapsed_h` 3.67 and 10.33; `delta_angle_h` = angle of (state change /
  predicted chord) in hours of the 24 h circle; `ratio` = modulus ratio; `projection` = Re(delta conj c)/|c|^2 = per-unit rho contribution).
  Loader: `compute_a252.Data("GSE118280")` + `states(d.y, WF)` (cache `exploratory/A252_elapsed_time/output/cache/GSE118280.parquet`).
  Median projection 1.41 (3.67 h) and 1.27 (10.33 h); per-person angles are noisy (median angle -0.50 and -2.76 h), so draw the pooled statistic
  with the sets, not per-person needles alone.
- Gene sets: `fig1_rotation_sets.csv`: pooled rho of the clock (1.265, reproduces A252 H252.1) and of the 200 matched (median 0.008, q95 0.109 in
  the scored table; sd 0.073) and 200 responsive pseudo-clock sets (median 0.232, q95 0.738; sd 0.316). Same sets as the scored run (seeds
  of A252).
- Seven-dataset pool (assumed times) and fresh studies: `exploratory/A252_elapsed_time/output/score_tests.csv` (rho 2.970; matched q95 0.205;
  responsive median 0.401, q95 1.201; without PER1/NR1D1 3.566), `score_datasets.csv` (rho per dataset x interval, implied midpoint hour vs
  protocol hour: 13 of 14 within 1 h), `exploratory/A256_elapsed_replication/output/score_tests.csv` (fresh units rho 2.533; matched q95 0.275;
  responsive q95 0.779; 17 of 20 cells within 2 h: `score_cells.csv` has `implied_midpoint_h` vs `protocol_midpoint_h` per arm = a ready identity
  scatter, 20 points). The per-set values of these pooled sets are not saved (only median/q95); per-person loaders for the other datasets are the
  same `Data(acc)` objects (caches in `A252.../output/cache`, `A256.../output/prep/*_expr.parquet`). Only GSE118280 was run per person here.
- Heart, morning vs afternoon surgery (A174): `exploratory/A174_v3_heart/output/v3_scores.csv` row `primary`: 16 patients (8 AM, 8 PM), pairing
  p 0.0005, angle PM - AM = 19.73 h against 18 h expected (error 1.73 h; arms 19.38 h / 19.66 h with 4 + 4); all variants 19.4 to 19.7 h.
  Per-patient values: `v3_heart_donors.parquet` (public; not read). No gene-set values for this test were found.
- Note: storyline "rho 1.265 in 15 men (matched q95 0.108, responsive q95 0.738)": matched q95 in the table is 0.1085, as quoted.

## 4. Positive controls

**Hour of death (A270).** `manuscript/figures/data/fig1_hour_of_death_sets.csv` (from `exploratory/A270_responsive_time/output/sets_human.csv`;
columns `set, kind, R, p_R, offset_h`). Clock genes (kind `clock`) R 0.631 (p 0.001); 200 responsive sets: median 0.073, q95 0.149; 200 matched:
median 0.054, q95 0.137 (`tests_human.csv`; all 200 sets of each below the clock). The 244 donors are fast deaths; baboon version
`sets_baboon.csv`/`tests_baboon.csv`. Core (without trio) 0.627 is only in the RP.

**Pairing of tissues of one person (A251, A255, A348).** `manuscript/figures/data/fig1_living_pairing_sets.csv` (columns `test, core, name,
family, set, value`; `family` clock / matched / responsive / responsive_broad, 200 sets each; `core` False = 14 genes, True = core loop without
PER1, PER2, NR1D1). The 200 values per set were NOT stored by the scoring runs; they are recomputed with the A285 builders (`draw(None)`),
and the clock values reproduce the scored ones (0.628, 0.813, 0.594, 0.533, 0.686) and the core values of A348 (0.573, 0.696, 0.510, 0.311, 0.719).
Medians / q95 over the sets (14 genes | core):
| test | clock | matched med / q95 | responsive med / q95 | broad responsive med / q95 |
|---|---|---|---|---|
| skin sites, same layer (H251.1) | 0.628 | 0.198 / 0.380 | 0.368 / 0.420 | 0.230 / 0.379 |
| core | 0.573 | 0.214 / 0.472 | 0.376 / 0.470 | 0.279 / 0.398 |
| skin layers, same site (H251.2a) | 0.813 | 0.192 / 0.373 | 0.657 / 0.770 | 0.287 / 0.518 |
| core | 0.696 | 0.227 / 0.458 | 0.565 / 0.712 | 0.329 / 0.638 |
| surgical fat-skin pairs pooled (A255) | 0.686 | 0.229 / 0.396 | 0.366 / 0.530 | 0.266 / 0.449 |
| core | 0.719 | 0.198 / 0.406 | 0.369 / 0.507 | 0.267 / 0.450 |
| MuTHER fat-skin (A255, 680 persons) | 0.533 | 0.121 / 0.304 | 0.200 / 0.325 | 0.115 / 0.283 |
| core | 0.311 | 0.106 / 0.328 | 0.157 / 0.348 | 0.114 / 0.278 |
- Calibrated p (`exploratory/A285_companion_calibration/output/a348/*/tests.csv`, `a320/*`): MuTHER core falls to the line against matched
  (p_cal 0.057, matched family) and responsive (0.197), but not against the broad family (0.018); skin sites / layers core pass matched and broad
  (p_cal 0.008-0.024), responsive narrow only H251.1.
- Fat versus cell line (A255): `exploratory/A255_living_tissues/output/score_tests.csv`: fat-skin r 0.533 (680 persons) vs fat-LCL 0.042
  (794; clock_specific False) and skin-LCL 0.066 (679); H255.2 r(fat,skin) minus mean r(tissue, cell line) 0.479 [0.432, 0.510]
  (`score_descriptive.csv`); twins `score_twins.csv`: fat 0.520 (357 pairs, MZ 0.522, DZ 0.520), skin 0.589, cell line 0.384; minus cell line
  0.135 / 0.204. Two scRNA pairs: GSE73439 sc fat-visceral fat r 0.648; GSE133979 muscle-sc fat 0.747.
- Skin sites (A251): `exploratory/A251_skin_sites/output/score_tests.csv` (6 same-layer pairs, 3 same-site layer pairs).

**Hepatocyte Bmal1 knockout (A111 H111.3 / compass rerun).** `exploratory/A111_feeding_controls/output/a111_h111_3.csv` (filter
`dataset=='manella2021' & variant=='primary' & contrast.str.startswith('AL:')`; 24 vs 24 mice): liver d* -0.287 [-0.411, -0.118] (coupling
0.967 -> 0.676), WAT -0.009 [-0.089, 0.055], lung +0.019 [-0.045, 0.087]; liver minus WAT -0.278, minus lung -0.306. Compass rerun A478
(`exploratory/A478_full_rerun/output_mouse/c1_manella_blko/{comparison,reading}.csv`): liver "less coupled, quieter, noisier"; coupling change
-0.50 [-0.74, -0.26], amplitude x0.25 [0.16, 0.40], noise x2.12 [0.83, 5.42], shift -0.76 h (p 0.089); WAT and lung "no host" (two anchors only;
cannot be read). The d* -0.318 [-0.477, -0.159] of A470 is in RP (A470 table) from `exploratory/A470_compass_port_check/output/report.csv`
(proxy interval). A558 does not rerun this control (its folders are `untimed/intensive_care*`). Storyline's "-0.318 [-0.484, -0.152]" differs from the
A470 proxy interval [-0.477, -0.159]; source file for the first not found.
Inverted feeding (offset control): `a111_h111_1.csv`: Xin NRF -> DRF untimed liver +8.82 h vs timed +9.22 h (Fisher-Lee 0.988, exact p 0.042); Manella
ad libitum -> day feeding FAIL by design (3 tissues, p_min 0.167). Slide loader: `presentation/scripts/positive_controls.py`.

## 5. False claims and calibration of the gene-set families

- Simulated no-clock data (A209 / A209b): `exploratory/A209_gate_companion/output/tests.csv` and `.../a209b/tests.csv`, `rates.csv`. Gate alone
  passes 26/150 = 0.173 (arm N) and 13/150 = 0.087 (N_b); gate plus matched set 0/150 (H209.1, H209b.1); gate plus matched plus responsive 0/150 in the
  responsive-null arms (0/300 for N_resp pooled). Power in the true-coupling arm W: claim_matched 0 at c=0, 0.17 / 0.87 / 1 / 1 at c = 0.25 / 0.5 /
  0.75 / 1 (rates.csv, 30 per cell; `claim_gate` 0.73 / 1 / 1 / 1 at c = 0.25...). Gate pass rate in W is 1.0 even at c = 0 (the gate alone does not
  separate coupling from a shared state; the gene set does). Note: `rates.csv` N rows show gate_pass 0.2 in each c cell (30 reps each).
- Gate specificity: `exploratory/A154_gate_calibration/output/v154_2_null.csv`: share p < 0.05 under null 0.0375-0.0575 in 8 designs (V154.2 PASS);
  V154.1 (N0 pass <= 0.085) FAIL in 1 of 8 designs (max 0.085); V154.3 coverage fails (2 of 24) (`summary.csv`).
- Placebo calibration of the gene-set families (rejection rate of "clock > q95 of the sets" when pairing is destroyed; band 0.0646):
  `exploratory/A285_companion_calibration/output/{a251,a255,a138,a227}/tests.csv` (column `placebo_rate`, `family`) and A320 `.../output/a320/*/tests.csv`
  (`responsive_broad`). Matched 0.0465-0.0595; narrow responsive 0.076-0.204 (not calibrated); broad responsive (376 genes) 0.0495-0.0635 over 8
  tests. Per-draw values `draws.npz` are placebo draws (2000 x 401: clock + 200 + 200 sets per draw), usable for a distribution of placebo
  clock values and false-claim histograms. Loader checked: `np.load(.../a255/draws.npz)["muther fat-skin"].shape == (2000, 401)`.
- Stage-1 statistic (S1): `exploratory/A501_pattern_likelihood_offset/output/tests.csv` (LR' false positives <= 0.055; LR' - C power +0.030 mean;
  H501.4 PASS), `rates.csv` (power per scenario and n; call_C / call_LR / call_LR2 with Wilson intervals).
- Shape rule (S1): `exploratory/A509_half_sample_shape/output/tests.csv` (H509.1-5 PASS), `contrast.csv`, `single.csv` (19,600 rows; false shape flags
  20/52 -> 1/52 is a storyline number not found in these CSVs; check the A507/A509 RP entry).
- Coupling attenuation and spread bias (S1): `exploratory/A154_gate_calibration/output/a162/summary.csv` (V162 FAIL: 19 of 32 and 16 of 32 cells
  pass), `exploratory/A258_spread_bias/output/summary_bias.csv`, `v258_1_bias.csv` (arm vs pooled prior, d* bias by psi_anchor, n, window).
- Flip table (A510): `exploratory/A510_stage1_lr/output/flips.csv`, `anchor_changes.csv`, `detached_changes.csv`.

## 6. Other per-panel pointers

- Scheme panels need no data. For a real worked example use a public per-person pair: GSE118280 adipose (see 3, same Data object gives each man's
  state vector at three clock times), or skin layers `results/figure_1/output/method/` (`skin_truth_boot.csv`).
- Phase rings (`rings.leave_one_out`): public example inputs: `fig1_rotation` cache `A252.../cache/GSE118280.parquet` (log expression, 14 clock genes
  among the columns); GTEx tissue-level binned values are already in `manuscript/figures/data/gtex_binned_genes.csv` / `gtex_binned_plane.csv`.
- Storyline checks: circular r values, 0.945 [0.907, 0.972], median error 0.35 h and amplitude r 0.976 match `exploratory/A123_working_hours/output/tests.csv`
  (not reprinted here); the compass rerun gives 0.925 (0.845-0.970) and amplitude r 0.869 (A470, RP), i.e. a lower amplitude agreement than the
  old pipeline: say which one the figure uses.

**Correction (main session):** the epithelial mean of the injured colon is in `exploratory/WP0_integrity/output/a21_shift_without_lymphatic.csv` (-8.92 h untimed, -9.03 h timed); Figure 1E draws it.
