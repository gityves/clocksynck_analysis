# A427 inventory: per-cancer and per-subtype estimates of the cancer arc

Assembled by `build_inventory.py` from existing output files only (55 source files, 2,014 rows in `estimates.csv`;
`coverage.csv` counts cancers, intervals, SEs and companions per readout). **No cross-cancer statistic was computed**:
no pooled estimate, no Q / I2 / tau, no meta-regression, no correlation across cancers. Rows labelled "pooled" in the
sources (A402c, A403c) were dropped. The only per-cancer derivations are (a) gain and departure ratios of two copied
numbers of the same cancer (A304 / A304r, as the atlas does), (b) a 90 % normal-approximation interval est +/- 1.645 SE for
the A424 slopes (flagged in `ci_type`). Everything else is a copy.

Columns: as requested, plus `cancer_label_in_source` (set when a coarse label such as colorectal / lung was mapped to
CRC / LUNG; `lung_mixed`, `unspecified`, `other` are kept as in the source). `z_vs_companion` is filled only where the source
reports it (A401, A423); companion SD is not on disk elsewhere, so no z was computed. Where a source gives a null mean or
null SD (permutation null, not matched sets) it is in `notes` or `companion_median` (flagged in `notes`). Intervals are bootstrap
90 % unless `ci_type` says otherwise. Per-cancer intervals for several families do not exist on disk (see gaps).

## Coverage by family (cancers; uncertainty; companion)

| family | amendments | cancers | uncertainty on disk | companion on disk |
|---|---|---|---|---|
| bulk paired TCGA (10 cancers, 517 pairs) | A138, A304 A3, A304, A424, A175, A221, A87, A83 | BLCA BRCA COAD KIRC KIRP LIHC LUAD PRAD THCA UCEC (A221: 13 projects incl. ESCA KICH LUSC STAD) | A304 A3 corr / gain / cT: bootstrap 90 %; A424 slopes: SE; A138 pairing: 90 % from A3; others none | A138: responsive median and q95, matched14 median (per cancer, no matched q95); A221: random-gene share down |
| bulk paired CPTAC-3 (713 pairs) | A304r, A186 | LUAD KIRC(CCRCC) LUSC SKCM HNSC PAAD UCEC STAD | none per type | none per type (pooled only) |
| bulk tumour-only TCGA | A83 share, A171, A172, A97, A213, A215, A217 | A83 / A171 / A97: 11 projects (BLCA BRCA COAD KIRC KIRP LIHC LUAD OV PRAD THCA UCEC); A172: 12 other projects (CESC ESCA GBM HNSC LGG LUSC PAAD PCPG READ SARC STAD TGCT); A213 / A215: 18-23 projects (descriptive T only) | none (null SD / MDE in notes) | null mean (A83, A171, A172) |
| bulk subtype | A219, A127, A166, A170, A175, A217 (counts), A224, A388, A424 | see subtype table | A127 PAM50: interval in file; others none | permutation or pseudo-clock null in A127, A166, A170, A224 |
| single cell, cancer cells | A401, A423, A388, A410, A411 | A401: 17 labels with a host (BLCA BRCA CESC COAD ESCA HNSC KIRC LIHC LUAD LUSC OV PAAD PRAD STAD THCA lung_mixed unspecified); A423: 16 | bootstrap 90 % (c, amplitude ratio, offset); A410 / A411 slopes 90 % | matched median, q95, z (A401, A423, A388) |
| single cell, stroma | A387, A387 part 1, A389 | A387: 5 coarse groups (CRC, LUNG, LIHC, PRAD, other); part 1: 10; A389: 15 organs (tumour and normal samples; organ not cancer-type labels) | A387, A389: bootstrap 90 % | A387: matched q95 and responsive q95 only |
| single cell, immune and composition | A403b / c, A416, A426, A402b, A404, A414, A402c | 12 (BRCA CESC COAD ESCA KIRC LUAD OV PAAD PRAD STAD THCA lung_mixed); A426: 4 + unspecified | slopes: bootstrap 90 %, SE; A404: 90 %; A402b, A414: none | matched and responsive median, q05, q95 (A403 family); A402b: matched / responsive median, q95; A414: none |
| prognosis | A97 | BLCA BRCA COAD KIRC KIRP LIHC LUAD THCA UCEC | SE of log HR | none |

## Gaps (per-cancer values that do not exist as files)

- **A191-A194, A198 (prognosis):** run on breast cohorts (SCAN-B, METABRIC, pooled trials); no per-cancer HR. Only the archive A97 TCGA log HR per cancer exists.
- **A304 / A304r gain ratio per cancer:** point estimates only, no SE or companion per cancer; per-cancer matched / responsive distributions exist only pooled. A424 gives per-cancer SEs for the slope, not companions.
- **A175 / A186 pairing vs proliferation:** point estimates per cancer, no SE; CPTAC and TCGA tertiles of 6-72 pairs.
- **A221:** per gene per cancer log2 fold changes without SE (pooled L, Delta only); A222-A224 have no per-cancer rows.
- **A127-A224 tumour-only contrasts:** per-project T exists only for A171 (11), A172 (12), A97; A213 / A215 / A217 / A219 are per-project descriptive values (n matched cells 1-9) without nulls. Pooled tests only for A210, A224, A218.
- **A387:** cancer types are pooled into five groups, and gastric / liver / prostate lack anchors for some compartments (error rows dropped).
- **A389, A391:** class phase is per organ, not per cancer; A391 (proliferation contrasts) is pooled over cancers; no per-cancer file.
- **A227, A271 (immune pairing vs companions per cancer):** only eligibility counts per cancer; per-cancer coupling is in A404 (no responsive per cancer).
- **A402b / A414:** no interval; A414 has no companions.
- **Single-cell cancers with no stroma host** (kidney_unspecified, SCLC, SARC) are excluded in A401.
- **Subtype data requested but absent:** thyroid BRAF / RAS and CRC CMS 1-4 appear in no output (TCGA CIN / GS / MSI / POLE is in A217 and A219); lung LUAD / LUSC and kidney ccRCC / pRCC exist only as separate projects (KIRC / KIRP, LUAD / LUSC) in TCGA / CPTAC, and LUAD vs mixed in A388 scheme B.

## Comparability and recommended effect-size scale

| quantity | comparable across cancers? | recommended scale |
|---|---|---|
| Coupling c (cancer cells, immune, tumour vs normal, A401 / A387 / A388 / A404 / A423) | No on the raw scale: scales with host spread; intervals hit the 0 boundary | z vs per-cancer matched sets (A401, A423 report z) or d*-standardised coupling, or z2 / psi; never raw c across groups at unequal spread |
| Tumour-normal pairing corr (A138 / A304 A3) | Partly: depends on n pairs and normal reliability | excess over matched / responsive median; Fisher z of corr with n - 3 weights only with companions as a calibration |
| Gain G, gain ratio, loudness ratio, amplitude ratio | Yes | log ratio (zero at no change); SE from bootstrap interval width / 3.29 |
| cT, gain to body time | No: leans on GTEx reliabilities | descriptive only |
| Slopes of loudness / immune readouts (A403 family, A410, A411, A424) | Yes | slope in SD units with bootstrap or model SE (SE = boot_sd in file for A403 family); ask for blind replication status (A426 failed) |
| Composition / program phase correlations (A402b, A414) | Yes | excess r over the null (A402b gives r with matched companions in the same file; excess in notes), Fisher z |
| Phase offsets (A387 peak, A389, A404 offset, A401 offset) | Only on a common axis with common-axis companions; random gene sets share a cross-tissue phase near 0 (A371 rule) | hours with SE from the 90 % interval; do not test organ order |
| Coherence contrasts T (A171, A172, A213-A219) | Yes (same statistic, different power) | T with null SD (MDE) as precision proxy; no SE on disk, so register how SE is obtained (e.g. null SD) |
| Clock-shaped share (A83) | Yes | share minus its null mean (both on disk), logit if modelled |
| Level change (A221 lfc) | Yes | log2 fold change (no SE) |
| Prognosis (A97) | Yes | log HR with SE |

Cancer-level covariates already on disk: n pairs and median ABSOLUTE purity per TCGA cancer (A138 h138_8 per_cancer; notes in A138
H138.8 rows), proliferation vs purity correlation and ABSOLUTE coverage (A424 corr, coverage; notes in A424 rows), GTEx tissue and
GTEx reliability (A304 A3 notes), host reliability per single-cell cancer (A401 notes; A402c rows: split-half host-phase reliability and
phase SD in hours), cancer-cell UMI depth (A423 notes), A83 share and A138 pairing alongside each A401 row, and
the TCGA proliferation spread within cancers is only implicit (A175 tertile n). A host spread or d* per cancer is NOT on disk
except at coupling-test level for A388 breast ER (d*, se); a per-cancer d* would have to be recomputed.

## Subtype-level data (n)

| cancer | subtype contrast | readout | n | source |
|---|---|---|---|---|
| breast (TCGA) | PAM50: LumA 499, LumB 197, Basal 171, Her2 78, Normal 36 | counts (A217) | 981 | `subtypes_tcga.csv` counts in estimates |
| breast SCAN-B | PAM50 coherence LumA 1,642, LumB 728, others | A127 coherence + interval; ER- vs ER+ T | 3,073 | A127 |
| breast METABRIC | LumA 700 vs others 908; ER- vs ER+ | A219 / A166 | 1,608 / 1,937 | A219, A166 |
| breast TCGA | LumA 499 vs others 419 coherence; pairing luminal vs basal+HER2 (79 vs 24 pairs) | A219, A175 | 918; 103 | A219, A175 |
| breast single cell | ER+ 12 vs ER- 7 (malignant coupling); ER- 16 vs ER+ 22 (A170) | A388, A170 | 19; 38 | A388, A170 |
| lung | LUAD vs LUSC as separate projects (LUAD 502, LUSC 464 in A217; CPTAC LUAD 215, LSCC 96); LUAD vs mixed (A388 B: 20 vs 8) | various | | A171, A172, A304r, A388 |
| kidney | KIRC 351 vs KIRP 271 (separate projects; paired 72 vs 32) | A138, A304 A3, A175 | | per-project rows |
| colorectal (COAD / READ) | CIN 226, GS 49, MSI 60, POLE 6 (COAD); READ CIN 102, GS 9, MSI 3, POLE 4; coherence per subtype in A219 | A219 | | A219 |
| head and neck | HPV+ 70 vs HPV- 413 (coherence 0.570 vs 0.398 in A219, n 57 / 104 in the cell set) | A219 | | A219 |
| gastric | CIN 222, EBV 30, GS 50, MSI 73, POLE 7; A219 coherence per subtype | A219 | | A219 |
| uterus | CN-high 163, CN-low 146, MSI 146, POLE 48 | A219 | | A219 |
| esophagus / cervix / sarcoma / testis / glioma | ESCA CIN 74 vs ESCC 90; CESC adeno 43 vs squamous 229; SARC DDLPS 46 / LMS 83 / MFS-UPS 80; TGCT seminoma 62 vs non-seminoma 82; LGG IDH-codel 167 / non-codel 246 / wt 92 | A219 | | A219 |
| thyroid BRAF / RAS, CRC CMS | not in any output | | | none |

A217 / A219 subtype contrasts are TCGA tumour-only coherence with pooled tests; only breast showed a subtype effect
(A219 H219.2, H219.3 pass, clock-specific; A224: shrinks to +0.101 after cis copy-number adjustment, not clock-specific).

## Caveats for the registration

1. Cancer labels differ between sources (TCGA projects, single-cell labels, coarse A387 groups, organ names in A389); the `cancer` column harmonises only obvious cases.
2. Single-cell patients overlap across A401 / A403 / A410 / A411 / A414 / A423 / A426 (same cohorts, different readouts); A426 patients are new. Estimates from different readouts of the same patients are not independent.
3. A403b / c / A416 slopes were post hoc on seen data; A426 (blind, `a426/score/per_cancer.csv`) did not replicate. Rows from A426 carry no matched companions per cancer.
4. TCGA and CPTAC rows are separate families; A304r vs A304 and A186 vs A175 are replication pairs.
5. Gene-set drop rule: rows are 14 genes unless `gene_set` = core (A401, A423, A388, A387, A404, A389). Differences core minus 14 are not interpretable as gene attribution without the A336 null.
6. A401 `cancer_cell_coupling_c_mal` of small cancers (n 10-20) have intervals spanning 0 to 1; boundary types are in the notes.
7. Controlled-access GTEx rows: none are included (A304 A3 carries only the per-tissue GTEx reliability aggregate).
