# Data map, Figure 6 (written 2026-12-23; all loaders in `paper/manuscript/figures/loaders.py`, every call below was run)

Import: `import loaders as L` (from `paper/manuscript/figures/`, run with the sccc python, `OMP_NUM_THREADS=1`). Paths are relative
to `paper/`. All data here are TCGA / public cohorts (per-sample values allowed). Numbers printed by the loaders.

## 6a Hero: paired tumour / normal clock angle per patient
- `L.tcga_pairs()` (3 s): 517 rows = patients; columns `cancer, patient, zt, zn` (complex clock-plane state of the tumour and of the same
  patient's normal tissue, one projector for both, each centred within its sample type), `phase_t_h, phase_n_h` (angle x 24/2pi, [0,24)),
  `gated` (all True). n per cancer: BLCA 19, BRCA 112, COAD 41, KIRC 72, KIRP 32, LIHC 50, LUAD 58, PRAD 52, THCA 59, UCEC 22.
- CAVEAT for the picture: states are centred within sample type, so the absolute phase is arbitrary (a common rotation per cancer
  and a free tumour-normal offset). Draw angle(tumour) against angle(normal) per patient, or the wrapped difference, and the
  registered pairing is the Poisson-corrected |complex correlation| (tumour vs normal), NOT the raw correlation of the columns.
  `np.abs(np.mean(zt*np.conj(zn)))/...` of the raw columns overstates it (noise not subtracted). The identity line is only
  meaningful after removing one constant rotation per cancer (`np.angle(np.sum(zt*np.conj(zn)))`).
- Raw expression behind it: `L.tcga_expression()` 1,034 rows (517 patients x tumour/normal), cols `unit, condition, cohort, depth,
  age, stage, histology` and the 14 clock genes (counts). `condition` values of `unit`: tumour / normal as in `_shared.LEVELS`.

## 6b Pairing per cancer over gene sets
- `L.pairing_per_cancer()` (A138 H138.4, `exploratory/A138_cancer_estimability/output/score/per_unit.csv`): `cancer, n, statistic, null_mean, p`.
  BLCA 0.521 (19, null 0.210, p 0.005), BRCA 0.321 (112), COAD 0.206 (41, p 0.19), KIRC 0.425 (72), KIRP 0.286 (32, p 0.072),
  LIHC 0.489 (50), LUAD 0.488 (58), PRAD 0.427 (52), THCA 0.300 (59, p 0.007), UCEC 0.084 (22, p 0.87). p < 0.01 in 7 of 10 (COAD, KIRP, UCEC not).
- `L.pairing_pooled()`: pooled 0.3647, null mean 0.1216, null q95 0.1571, matched-set q95 0.2605 (median 0.1936), p 1e-4, 517 pairs, 10 cancers.
- Gene-set values per cancer: `L.pairing_gene_sets()` (A285/A320, `A138.../output/responsive/per_cancer.csv`): `registered, per_free (no PER genes),
  responsive_median, responsive_q95, matched14_median, matched12_median` per cancer (no per-cancer matched q95; only the median). The
  pooled rows (permutation null 0.157, matched 14-gene q95 0.260, responsive q95 0.310) in `L.pairing_pooled_sets()`. Per-set draws
  are not stored per cancer (`A138.../output/responsive/stratified_null.csv` has stratified nulls; not inspected).
- Blind additions (A401): `L.a401_additions()` (`A401.../output/score/per_cancer.csv`, first row of each cancer): `bulk_pairing` STAD 0.263, ESCA 0.512,
  HNSC 0.259, LUSC 0.279, BLCA 0.521 ...; the number of pairs / p are NOT in the table (storyline: STAD 34, p 0.10; ESCA 13, 0.035; HNSC 43,
  0.065; LUSC 51, 0.020). Matched sets of those cancers: `A401.../output/score/matched_<CANCER>.csv` (not inspected).
- Heterogeneity: `L.a427_pairing_forest()` (A427 P1, 12 cancers, excess over matched, pooled 0.166 (0.061-0.270), I2 0.60).

## 6c Breast surgery cohort (A200; public GSE233242, one row per patient)
- `L.breast_surgery()` (`presentation/output/living/breast_patients.csv`): 42 rows, `resection_h` (recorded 08-18 h), `internal_h` (13:00 rule), `error_h`.
- `L.breast_summary()`: Spearman 0.558 vs pseudo-clock median -0.053, q95 0.215 (200 sets, `L.breast_null()`); median |error| 1.42 h vs 2.28 h
  (shuffled); tumour alone 0.517, normal alone 0.528. Tumour-alone and normal-alone estimates are NOT stored per patient (only the
  summary); getting them needs `presentation/scripts/living_breast_compute.py` (~min) edited to keep `row[...]`. Say if wanted.

## 6d Cell classes inside tumours (coherence C and coupling c)
- `L.class_coherence()` (A447 `tests.csv` + `matrix.csv`, readout 14): index unit; C, matched_q95, responsive_q95, clock_specific, patients, median per-cancer c.
  cancer_cells C 0.424 (q95 0.043; c 0.171), fibroblast 0.807 (0.073; 0.596), endothelial 0.695 (0.078; 0.604), mural 0.685 (0.082; 0.624),
  myeloid 0.265 (0.033; 0.334), T_NK 0.072 (0.083, not beyond; 0.165), B_plasma 0.006 (0.061; 0.023). `L.class_matrix()`: the same per cancer.
- Healthy comparison: DISAGREEMENT with the storyline ("open symbols from Figure 2d"): no table of healthy C per class exists.
  Available: `L.healthy_class_coupling()` (A453 `descriptive.csv`): c* (common spread) per organ fit and family (SV, par, mye, lym), and
  per-type coupling / gain per organ in `exploratory/celltype_organ_atlas/output/score_types.csv`. A healthy coherence per class would need a new run.
- Tumour vs healthy cancer cells: `A401.../a453/score/families.csv` (Delta c* parenchyma -0.398 (-0.491 to -0.282), myeloid -0.126).

## 6e Stroma needle
- `L.stroma_needle()` (A387 `part2_tests.csv`): per kind x readout: peak_h (+ = tumour peaks later, figure convention), 90 % interval, volume_ratio
  (tumour / normal counterpart) with 90 %, coupling, normal_coupling, matched_q95.
  fibroblast core: peak -0.072 h (-0.765 to 0.628), volume 0.685 (0.513-0.863), c 0.403 vs normal 0.766 (n 116);
  fibroblast 14 genes: peak 0.013 (-0.681, 0.613), volume 0.800 (0.633-0.975), c 0.439 vs 0.686;
  endothelium 14: peak 0.317 (-0.351, 0.882), volume 1.017 (0.863-1.201), c 0.564; core: -0.238, volume 0.824 (0.647-1.033), n 135;
  epithelium (cancer cells) 14: peak 0.937 (-0.83, 2.32), volume 0.635 (0.38-0.998), c 0.099 (n 96), core 0.032.
- NOTE storyline: "peak -0.07 h, loudness 0.69 core / 0.80 on 14 genes" reproduced. The storyline says endothelium loudness 0.82 (core).
  Per-cancer: `A387.../score/per_cancer_tests.csv`; the 14-gene needle for fibroblasts is +0.01 h, the core -0.07 h.

## 6f Stromal sharing per cancer (forest)
- `L.stroma_sharing_forest()` (A427 P2, `A427.../forest_long.csv`): `label, effect, se, lo95, hi95` for 13 cancers + pooled_HKSJ 2.93 (2.02-3.85) +
  prediction 0.26-5.60. e.g. THCA 6.76, COAD 4.84, STAD 3.59, ESCA 3.41, ..., BRCA 1.92 (-0.04, 3.88), PAAD 1.78, LIHC 1.34, HNSC 1.12. `core=True` for the core loop.
  The "9 of 13 beyond the gene sets" call is per cancer z against 200 matched sets (z shown here is that z); lung rows are not in P2.

## 6g Clock-gene changes tumour vs normal (A221)
- `L.clock_gene_changes()` (`A221.../output/per_gene_project.csv`, 182 rows = 14 genes x 13 projects): `project, gene, lfc_paired, lfc_gtex (GTEx-based design),
  down_paired, down_gtex, peak_h` (reference peak, from the waveform, for gene ordering). Pooled results `results.csv` (L = -0.330, p 0.005, Holm 0.010).
  Check units of lfc (log2 of the normalised ratio per `A221` script) before labelling the axis.

## 6h Glucocorticoid programme by compartment (A439) and PER1 against it (A433)
- `L.gc_by_compartment()` (`A428.../output/a439/pooled.csv`, variant GC, adjusted): estimate `a`, `ci_lo/ci_hi`, `comp_q05/comp_median/comp_sd`:
  cancer cells -0.533 (-0.789, -0.278; 17 cohorts, 145 patients; gene-set q05 -0.351, median -0.126), fibroblasts -0.557 (-0.827, -0.287; 93; q05 -0.081),
  endothelium -0.373 (-0.560, -0.187; 101; q05 -0.184), normal epithelium -0.151 (-0.260, -0.042; 108; q05 -0.065).
  `L.gc_companions()`: 200 gene-set values per compartment (`contrast, set, a`) for the grey dots (`null_strip`).
  A439 H439.1 (DiD cancer minus fibroblast) is +0.196 (-0.22, 0.61): the cancer-cell deficit is not larger than the fibroblast one (do not draw as "cancer-specific").
- `L.per1_vs_gc()` (A433 D2, 17 cohorts of cancer cells): `cohort, cancer, n, delta_unadj` (PER1 tumour minus adjacent), `dS_mean` (GC programme change). Pooled slope b 0.727
  (0.336-1.117), share of the stress-adjusted PER1 deficit 0.942 (D2), 1.015 (TCGA); `a433/tests.csv`, per-cancer `a433/per_cancer.csv`, companions `a433/companions_D2.csv`.

## Not stored / needs compute
- Per-patient clock phase of tumour-alone vs normal-alone in the living cohort; healthy C per class; per-cancer matched-set q95 of the pairing.

## Added 2026-12-23 (`fig6_data.py`)
- `data/fig6_breast_surgery.csv` (42 rows): `resection_h`, `internal_h_both` (13:00 rule, hours), `tangent_both`, `tangent_tumour_alone`, `tangent_normal_alone` (tangent scores, ordering only, > 0 later; single tissues have no hour estimate in the estimator). Spearman with the resection hour: both 0.558, tumour alone 0.517, normal alone 0.528 (reproduced).
- `data/pb14_classes.parquet`: columns donor, compartment (cancer_cells, fibroblast, endothelial, mural, myeloid, T_NK, B_plasma), cancer, stratum (cohort x chemistry), n_cells (absent for cancer_cells: A441 cache has none), depth, 14 clock-gene counts. Patients per class equal A447 `tests.csv` readout 14: B_plasma 407 (14 cancers), T_NK 501 (14), cancer_cells 603 (15), endothelial 510 (14), fibroblast 462 (12), mural 282 (13), myeloid 513 (15). Cancer cells here are the A441 unit (loosely labelled tumour epithelium / malignant, as in A447), not the purified A423 `epi_high` of Fig 7. Rings: use `rings.leave_one_out(rings.log_fractions(sub, genes), genes, strata=sub.stratum)` per class, pooling cancers (strata centre cohorts).
