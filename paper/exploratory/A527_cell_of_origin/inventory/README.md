# A527 inventory: healthy / normal epithelium + fibroblast + endothelium + mural per donor

Counts only (no gene column read). Threshold = A524 inputs rule: pseudobulk >= 50 cells per compartment (A401 `MIN_CELLS`);
A524 needs >= 10 patients with both arms and >= 2 anchors with >= 5 donors (A513 `MIN_ANCHOR`). "All four" = epithelium, fibroblast,
endothelium (non-lymphatic) and mural (pericyte / smooth muscle) each >= 50 cells in the same donor.
Files: `sources.csv` (114 rows), `sources_long.csv` (every source x epithelial label), `census_offline_joint.csv`,
`a524_patients.csv`; scripts in `scripts/` (`inventory.py`, `census_offline.py`, `build_sources.py`; run with `python -I`).
A524 patient check: epi_high + fibroblast patients per cancer reproduce `A513/output/inputs.csv` (BRCA 18, CESC 20, COAD 51, ESCA 61, LUAD 22, OV 44, PAAD 32, STAD 25, THCA 10, lung_mixed 26).

## Adjacent normal inside the A524 cohorts (same patients, same chemistry); summed over sources without duplicate copies, A524 patients in brackets; the pooled sums are not de-duplicated across tables
| cancer | best source | all four (A524 pts) | epi+fib | verdict |
|---|---|---|---|---|
| COAD | ERP149257 (6, 5), GSE236696 (3, 2); GSE178341 has 31 epi, 10 fib, 8 endo, 0 mural | 9 (7) | 53 (32) | epi+fib+endo 20; all four < 10 pooled |
| LUAD | GSE229253 (6, 5; snRNA 10x 3'), GSE308103 (6, 5; FFPE snRNA); GSE164789 19 epi+fib+endo, 0 mural | 12 (10) | 37 (18) | epi+fib+endo 37; all four from two snRNA cohorts |
| BRCA | SRP572743 | 5 (4) | 5 (4) | far below 10 |
| THCA | GSE281736 | 4 (3) | 5 (3) | far below 10 |
| lung_mixed | GSE310916 | 3 (3) | 5 (4) | far below 10 |
| PAAD / STAD / BLCA / HNSC | GSE212966, GSE183904 + GSE270680, GSE222315, OPSCC | 0 | 3 / 15 / 3 / 7 | no mural (STAD epi+fib+endo 3, GSE270680) |
| ESCA, OV, CESC, KIRC, LIHC, PRAD | none usable | 0 | 0 (KIRC 2) | no adjacent-normal sample in the cohort |
Caveat: the legacy A149 tables keep a compartment only if present in >= 60% of patients or >= 6; mural may be missing for that reason
(raw adjacent-normal mural counts exist only in the Census donor tables, which add no cohort: `cellxgene_tumour_a401/*_donors.csv`, 49 donors with a normal sample).
Within-patient healthy-vs-cancer on all four compartments is therefore possible only for LUAD (10 A524 patients, two snRNA cohorts) and, below 10, COAD (7).

## Healthy donors, locally built (Census A429 / A442 pulls, `cells/a4*_celltype_map/pseudobulk_*.parquet`; A453 loads these)
| organ (cancer) | all four | epi+fib | note |
|---|---|---|---|
| breast (BRCA) | 202 (any epithelium; luminal 134; luminal progenitor `adaptive secretory precursor` 100; hormone-sensing 101) | 272 | 311 donors, 10x v2/v3; also `organ_breast` 107 healthy donors |
| lung (LUAD) | 22 (AT2 22; AT1 20) | 90 | fibroblast 94 donors, mural only 26; HLCA table `lung_hlca` AT2 21 all four (healthy) |
| pancreas (PAAD) | 0 | 25 | ductal 37 / acinar 35 epi; stellate 27 = fibroblast; endo 22; no mural type pulled |
| colon (COAD) | 0 | 11 | 109 epi donors, fib 34, endo 0, mural 0 pulled (types < 20 donors dropped); `kong_colon` / `organ_colon` 17 / 13 epi+fib, no mural |
| kidney (KIRC) | 0 | 0 | no fibroblast type pulled; endo 77, pericyte 30 |
| liver (LIHC) | 0 | 0 | hepatocytes only |
| small intestine, heart, adipose, muscle | 0 | <= 4 | not cancer targets here |
Tabula Sapiens (14 donors) and GTEx snRNA (16 donors, <= 4 per organ) are too small (<= 6 donors per organ, all four 0).

## Census organs not pulled locally: joint counts from the cached Census obs counts (offline, `census_offline_joint.csv`; units dataset|donor, family >= 50 cells)
| organ (cancer) | all four | epi+fib | datasets |
|---|---|---|---|
| fallopian tube (OV) | 18 | 22 | 4 (secretory and ciliated epithelium; 21 mural donors) |
| uterus (CESC: only 1 cervix donor, so endometrium, not cervix) | 11 | 22 | 4 |
| stomach (STAD) | 4 (epi+fib+endo 6) | 14 | 1 |
| esophagus (ESCA, squamous) | 2 (epi+fib+endo 7) | 7 | 2 |
| prostate (PRAD) | 7 | 7 | 3 |
| bladder (BLCA) | 6 | 9 | 2 |
| thyroid (THCA) | 1 | 1 | 1 |
| ovary (OV surface epithelium not separable) | 6 | 8 | 2 |
| tongue / gingiva (HNSC) | 4 / 16 | 4 / 16 | 1 / 1 |
| colon + large intestine (COAD) | 7 + 7 (overlap not removed) | 21 + 21 | 3 + 3 |
| respiratory system (airway) | 19 | 30 | 5 |
| kidney (KIRC) | 13 | 21 | 1 |
| lung (LUAD) / breast | 58 / 221 | 119 / 280 | 13 / 5 |
These regex-based family counts are looser than the A429 fine-type rule (>= 20 donors per type) and not de-duplicated across datasets.

## Best source per organ and gaps
- BRCA: Census breast (202 donors) and `organ_breast` (107). LUAD / lung: Census lung (22) plus HLCA (21); mural is the limit (26 donors).
- COAD: no local healthy source with endothelium and mural; Census (7 + 7 at the cached counts) needs a new pull (types < 20 donors were dropped).
- OV: nothing local; fallopian tube is the candidate (18 all four, offline). PAAD: epi + fib + endo only (18), no mural.
- STAD (4), ESCA (2), THCA (1), CESC (no cervix), KIRC / LIHC (no fibroblast pulled; cached counts 13 / 0): no usable source at 10 donors.
- Census query could add: fallopian tube, uterus, prostate, bladder, skin, airway, colon (re-pull with endothelium / mural types), kidney, tongue and gingiva (HNSC). No network call was made.
