# Data map, Figure 7 (written 2026-12-23; loaders in `paper/manuscript/figures/loaders.py`, every call below was run)

Import `import loaders as L`; sccc python, `OMP_NUM_THREADS=1`. Paths relative to `paper/`. All data public (single-cell tumour atlases, cell
lines); per-patient values may be shown. Tumour compartments: `tumour:epi_high` = purified cancer cells (A423 HIGH half), `tumour:fibroblast`,
`tumour:endothelial`, `tumour:mural`.

## 7a Hero: cancer cells vs fibroblasts of the same tumours, per cancer (A524)
- `L.cancer_vs_fibroblast()` (`A513_cancer_classes/output/a524/per_cancer.csv`, 10 cancers): `cancer, n, estimate, sd, z, p, q05_z_off, q05_z_responsive, a513_class, q (BH), beyond_families`.
  estimate = cancer cells minus fibroblasts, coupling at a common host spread, net of counting noise (host = tumour endothelium + mural):
  BRCA -0.66 (n 17), CESC -0.49 (16), COAD -0.80 (29), ESCA -0.60 (55), LUAD -0.07 (20), OV -0.66 (37), PAAD -0.47 (25), STAD -0.40 (22), THCA -0.29 (10), lung_mixed -0.40 (13).
  All 10 negative; BH q < 0.05 in 6 (BRCA, CESC, COAD, ESCA, OV, STAD); beyond both families only ESCA and OV (OV is unpatterned: the storyline's "clock-specific in ESCA only" is
  H524.3 on the pooled-family rule, per cancer `beyond_families` is also True for OV; `partly_detached` True for ESCA only; mention in the caption).
  Pooled `L.a524_tests()`: E -0.353 (SE 0.061), Z -5.82, 244 patients, 10 cancers; off-plane percentile 0.085 (H524.2 FAIL), responsive 0.005.
- Both arms for a dumbbell: `L.arm_couplings()` (compass `reading.csv` of each A513 run; columns cancer, unit in {cancer cells, fibroblasts, endothelium, mural}, n, coupling, lo, hi, volume, offset_h).
  CAVEAT: these couplings are at each compartment's own spread, so (cancer - fibroblast) is not the A524 estimate (which is at a common spread, net of counting noise). Examples: ESCA 0.05 vs 0.62, BRCA 0.00 vs 0.65,
  COAD 0.01 vs 0.73, OV 0.01 vs 0.53, PAAD 0.17 vs 0.77, STAD 0.10 vs 0.60, CESC 0.15 vs 0.60, LUAD 0.48 vs 0.53, lung_mixed 0.22 vs 0.46, THCA 0.38 vs 0.53. Cancers without fibroblast arm (n < 10): KIRC, LIHC, PRAD (not in A524).
  Draw the dumbbell from `arm_couplings` (descriptive) and put the registered contrast (estimate, sd) as the right-hand dot or label; the two orderings agree (every cancer drops; LUAD least).
- Off-plane / responsive families per cancer: `L.a524_families()` rows `source (clock | off_i | responsive_i), cancer, estimate, sd, z` (axis coupling; 200 + 200 draws per cancer):
  median per cancer clock / off-plane / responsive: BRCA -0.63/-0.24/-0.10, COAD -0.83/-0.10/+0.04, ESCA -0.59/-0.04/-0.15, OV -0.62/-0.11/0.00, PAAD -0.42/0.00/0.00, STAD -0.54/-0.39/0.00, THCA -0.33/-0.65/0.00,
  CESC -0.52/-0.27/-0.17, LUAD -0.05/-0.11/0.00, lung_mixed -0.40/-0.44/-0.10. Use `null_strip` with the 400 draws as grey dots per cancer (z or estimate). Note the families have lower baseline coupling (storyline caveat: "not corrected").
  The gene-set bands the paper rule needs are therefore available per cancer; THCA, STAD, lung_mixed show off-plane planes losing as much (the "not shown clock-specific" panel).

## 7b Coherence against coupling map with classes
- `L.classes()` (A513 `classes.csv`, 14 cancers): `class` (detached ESCA; coupled PAAD; unresolved LIHC, LUAD, STAD, THCA, lung_mixed; unpatterned BRCA, CESC, COAD, OV; not beyond gene sets KIRC, PRAD; not readable HNSC),
  `n`, compass `coupling` with `coupling_lo/hi`, purified `a423_c / a423_lo90 / a423_hi90`, half-sample `e3_c / e3_hi`, `p_LR_adj_run` (pattern p), `beats_gene_sets`, `pattern_run`. ESCA c 0.048 (0-0.256; e3 upper 0.364); PAAD 0.171 (0.011-0.469); LUAD 0.475 (0.184-0.675; a423 0.555); BRCA/OV/COAD ~0.
- Coherence C of cancer cells and fibroblasts per cancer, q95 of gene sets: `L.coherence_matrix()` = A447 `matrix.csv` (readout 14), filter `unit in ('cancer_cells','fibroblast')`; columns C, matched_q95, responsive_q95, clock_specific, coupling, n.
  e.g. ESCA C 0.812 (yes), LUAD 0.732, lung_mixed 0.744, BRCA 0.271 (no), COAD 0.016 (no), OV 0.275; fibroblast C in 0.65-0.91 (table 7.1 of the storyline matches).
- Table 7.1 columns: `L.bulk_pairing_vs_class()` merges A401 (bulk pairing, c_mal) with A513 classes. Pooled: A513 `pool.csv` (cancer cells c 0.123 (0.052-0.195), I2 0.58; fibroblast 0.619 (0.549-0.689); endothelium 0.626; mural 0.718).
- NOTE: n in Table 7.1 (storyline) uses A423 patients (ESCA 65, STAD 29, ...) = `classes.n`; the compass `coupling_hi` is the 'compass upper bound' column (ESCA 0.256 here vs 0.364 in e3_hi: two intervals, as the storyline says).

## 7c Pictures of the data: phase rings of cancer cells and fibroblasts
- `L.cc_fibroblast_tables(cancer)` (cached in `data/pb14_<cancer>.parquet` for all 21 frames incl. unspecified ones; ~45 s the first time): clock-gene counts (14 genes) per patient and compartment, columns donor (`cohort|patient`),
  compartment, stratum (cohort x chemistry), n_cells, depth + the 14 genes. ESCA 205 rows (cancer cells 65 patients, fibroblasts 61, endothelium 59, mural 20); PAAD 108 rows (33 / 32 / 26 / 17).
- `L.stroma_phase(table)`: per patient the phase [h] of the host built from the stromal anchors (`Dataset.host`, >= 5 patients each; 65 patients in ESCA, 33 PAAD, 70 COAD).
- `L.rings(table, compartment, phase=None|stroma_phase)` -> (matrix 14 genes x 12 bins in reference-peak order, gene order, peak hours) via `rings.leave_one_out`, strata = cohort x chemistry.
  phase=None: phase from the other 13 genes of the same compartment (own clock); phase=Series: the patient's stroma phase (does the compartment follow the patient's time).
  Strength of the spiral (mean over genes of |projection of the z profile on cos(phase - gene peak)|; crude): ESCA cancer cells own 0.10, on stroma phase 0.10; ESCA fibroblasts own 0.18, on stroma phase 0.31;
  PAAD cancer cells own 0.21 / stroma 0.21; PAAD fibroblasts 0.21 / 0.32; COAD cancer cells 0.09 / 0.06, fibroblasts 0.20 / 0.33. So the ring pictures should show: fibroblasts a clearer spiral on the stroma phase than on their own; ESCA cancer
  cells (coherent, C 0.81) a spiral on their OWN phase of the same strength as PAAD but no gain on the stroma phase; COAD cancer cells grey. The 'own' ring of cancer cells is weak by this crude metric even in ESCA (C 0.81 is the covariance of the 14 genes'
  states between patients, which z-scoring per bin of 12 shows less clearly): check the picture before choosing the example; gene order (peaks): NR1D1 3.6, NR1D2 6.8, CIART 7.9, DBP 8.4, PER1 8.5, TEF 9.2, PER3 9.7, PER2 11.7, CRY2 15.0, CRY1 17.9, RORA 18.3, CLOCK 19.9, ARNTL 21.0, NPAS2 21.6 h.
- Phases from the cancer cells' own genes vs the stroma's: patients are in different cohorts (strata), so state the rotation is free per cohort (centred within strata) and that phases in the rings are internal, not clock time.

## 7d Cross-half and cross-site coherence (tumour-level state)
- `L.cross_half()` (A486 `per_cancer.csv`, unit cancer / fibroblast / endothelial / myeloid, readout 14): `C_x` (cross-half) vs `C_sum` (whole), `comp_matched_q95_x`, `p_x`.
  Pooled (A486 `tests.csv`): cancer cells C_x 0.434 vs whole 0.440 (14 cancers, 387 patients), fibroblasts 0.819 / 0.848. Per cancer (cancer cells): ESCA 0.792 / 0.815, LUAD 0.722 / 0.716, CESC 0.603 / 0.648, COAD 0.061 / 0.035, BRCA 0.154 / 0.219 ...
- `L.cross_site()` (A494 `tests.csv`): cancer raw 14 genes C_x 0.267 (p 0.015; 64 patients, OV + other), partial (host removed) 0.190 (p 0.042, matched q95 0.229, not beyond); fibroblasts raw 0.610. Per group `per_group.csv`.

## 7e Bulk pairing against cancer-cell class
- `L.bulk_pairing_vs_class()`: bulk_pairing (A138 / A401) vs `a423_c` (+ interval); ESCA 0.512 vs 0.049 (detached, pairs 13, mostly adenocarcinoma), STAD 0.263 vs 0.097, BRCA 0.321 vs 0.000, COAD 0.206 vs 0.011, LUAD 0.488 vs 0.555, PRAD 0.427 vs 0.330, KIRC 0.425 vs 0.303, THCA 0.300 vs 0.387, LIHC 0.489 vs 0.254.
  A522 partial rho 0.26 (H522.1 FAIL); do not draw a regression line, draw the points (a "no rank" message). Purity sign per cancer: `A138_cancer_estimability/output/h138_8/` (not loaded; storyline lists PRAD +0.33, KIRC +0.19, LIHC -0.19, THCA -0.15, LUAD -0.11). Number of pairs per added cancer not in a table (storyline: STAD 34, ESCA 13, HNSC 43, LUSC 51).

## 7f Colon epithelia (A445)
- `L.colon_epithelia()` (A445 `units.csv`): cancer cells C 0.016 (71 patients, matched q95 0.258), adjacent normal epithelium 0.743 (61; q95 0.329), copy-number-normal tumour epithelium 0.632 (33; q95 0.394). Paired difference normal - cancer 0.607 (p 0.071, 34 patients; `q1.csv`).

## 7g Running clock: cell lines
- `L.cell_lines()` (A529, A532): pooled C of 1,175 lines 0.337 (matched q95 0.023, responsive 0.013; 19 lineages); `lineage` per lineage (Lung 0.40, CNS 0.56, Skin 0.38, Bowel 0.45, ... with q95s); `reference` Lymphoid 0.474 (166), Myeloid 0.121 (62; not clock-specific), Fibroblast 0.779 (39).
  `lead`: A532 pre-mRNA lead (split estimator) ccle_pooled 0.61 h (0.43-0.80), gtex_skin 2.04 (1.77-2.35). Post hoc plane shape (one axis dominates: l2/l1 ratio 0.117 vs matched median 0.252) `A529.../output/posthoc_shape/plane.csv`, loadings `loadings.csv`.
- Per-line states are in `A529_cell_lines/output/units/*.parquet` (one per lineage; not inspected: could give phase rings of lines, phase from the other 13 genes).

## 7h Pooled cancer-cell numbers
- Pooled C 0.424 (A441), core 0.574; fibroblast 0.807 (`A441 score/tests.csv`, A447 `tests.csv`); coupling pooled 0.123 vs fibroblast 0.619 (A513 `pool.csv`); A388 0.146 vs matched q95 0.242 and A427 P3 (z 0.34, -0.19 to 0.87; `forest_long.csv`, readout P3_cancer_cells_cHIGH, 16 rows incl. pooled/prediction).

## Not stored / needs compute / disagreements
- Dumbbell arms at common spread per cancer with intervals: only the contrast has them (sd); the arm values are at own spread (above).
- A524 per cancer `beyond_families` is True for OV as well as ESCA; storyline says "H524.3 ESCA only" (pooled rule: also needs patterned): consistent with `partly_detached` (ESCA only). Draw OV as a loss "beyond families but unpatterned".
- Storyline Table 7.1 gives LUAD fibroblast c 0.452; A513 compass reading gives 0.531 (different host).
