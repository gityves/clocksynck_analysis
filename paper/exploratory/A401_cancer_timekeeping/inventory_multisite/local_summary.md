# Multi-site patients in the local A401 tumour sources (metadata only)

Question: which patients have cancer cells from >= 2 distinct sites / regions / times of the same patient. Only obs / metadata
and cell-type counts were read (no expression, no clock gene). Usable site = >= 50 cancer cells; "+stroma" = also >= 20
fibroblasts + endothelial cells at every counted site (mural not counted). Files: `local_sources.csv` (patient x site),
`local_patients.csv`, `local_by_source.csv`, `local_by_cancer.csv`; scripts in `scripts/` (`dump_obs.py`, `inventory.py`, `summarise.py`).
`in_pool` = the patient is among the 642 of `output/a441/cache/donors.csv` (same source + id).

## How sites were identified
- GEO h5ad (`geo/`, `a226/`): obs `sample`, `sample_type`, `sample_origin`, `tissue_label`, `lesion`, `tumour_layer`, `region`,
  `specimen`. Sorted fractions (CD45+/CD45-), cells vs nuclei, and library replicates of one tumour were merged, not counted as sites
  (GSE160269, GSE310916, GSE178341 fractions, SRP301444, SRP327758, ERP153272: no site).
- GEO pseudobulk builds (`geo_tumour_a401/*/pseudobulk.parquet`): `sample` column, n_cells per compartment.
- Census parquets: rows donor x `tissue_general` x compartment (`tumour:` only); site = organ. primary = the cancer's own organ.
  The MSK SPECTRUM ovarian data are in the pool as SRP329496 (scBaseCount copy kept); the Census copy
  (`mskspectrumallcell_b252b015`, author-labelled) is used here for the counts, same patient ids.
- Bassez 2021: `timepoint` (Pre / On anti-PD1) of the same tumour.
- Cancer cells = epithelial / malignant labels; stroma = fibroblast + endothelial (+ "Stromal" where the author lumps them).

## Per source (patients with >= 2 sites; "usable" = >= 2 sites with >= 50 cancer cells; pool = in the 642)
| source | cancer | publication | site type | pts >= 2 sites (in pool) | pts >= 2 usable | + stroma | sites |
|---|---|---|---|---|---|---|---|
| mskspectrumallcell_b252b015 (= SRP329496) | OV | Vazquez-Garcia 2022 (SPECTRUM) | primary/metastasis | 40 (40) | 36 | 36 | omentum, abdomen, ovary, uterus, intestine, fallopian tube, musculature, ... (2-4 per patient) |
| bassez2021 | BRCA | Bassez 2021 | timepoint (Pre / On anti-PD1) | 42 (33 Pre only enter the pool) | 33 | 33 | Pre, On |
| RCC_5af90777 | kidney (ccRCC) | multi-region ccRCC atlas (PD ids) | region a-e | 7 (4) | 5 | 3 | regions a, c, d, e |
| GSE144735 | COAD | Lee 2020 (KUL) | tumour vs border | 6 (4) | 4 | 4 | tumour, border |
| GSE191288 | THCA | not verified | left vs right lobe | 3 (3) | 3 | 3 | L, R |
| GSE181919 | HNSC | not verified | primary / LN / leukoplakia | 5 (0) | 3 | 1 | CA, LN, LP |
| GSE178341 | COAD | Pelka 2021 | 2 specimens | 2 (1) | 2 | 2 | TA, TB |
| combinedsamples_576f193c | LUAD | not verified (RU patient ids) | primary / LN | 2 (2) | 2 | 0 | lung, lymph node |
| thesinglecelllungc (LuCA) | LUAD | LuCA atlas (Maynard ids) | primary / LN | 2 (2) | 1 | 0 | lung, lymph node |
| GSE155698 | PAAD | not verified | 2 samples of P11 | 1 (1) | 1 | 1 | 11A, 11B |
| GSE212527 | SARC | - | biceps / pectoralis | 1 (1) | 1 | 1 | |
| GSE131907 | lung (LUAD) | Kim 2020 | primary / mLN / pleural effusion | 4 (0) | 2 | 0 | tL/B, mLN, PE |
| GSE125449 | LIHC | Ma 2019 | two samples (nature unstated) | 4 (0) | 0 | 0 | cancer cells < 50 in most |
| frozensamples_34f5307e | BRCA | not verified | breast mets | 1 (0) | 0 | 0 | brain, liver |

Sources with **no labels per cell** (obs has no cell type; marker typing would need expression, so n_cancer / n_stroma are NA
in the CSV and only total cells per site are given; not decided here):
| source | cancer | site type | pts (in pool) | total cells per site |
|---|---|---|---|---|
| GSE167297 | STAD | superficial vs deep layer | 5 (4) | 1.3-4.8k |
| GSE184362 | THCA | primary + left / right LN + subcutaneous metastasis | 5 (2) | 4.5-22k |
| GSE200972 | lung (LUAD) | lesion regions (TI / TM / TS, 2 regions in P3) | 4 (3) | 3.8-11k |
| GSE164789 | LUAD | synchronous lesions (IAC / MIA) | 2 (1) | 1.5-4.7k |
| GSE308103 | LUAD | two samples of P7 | 1 (1) | ~10k |
| GSE183904 | STAD | primary gastric + peritoneal metastasis | 1 (0) | 1.7-3.4k |
| GSE293189 | BLCA | Tumor1 / 2 / 3 | 7 (2) | 0.5-2.8k |
| ERP156718 | lung | central / subpleural margins (sample titles) | 5 (5) | 3.7-8k |
| ERP149257 | COAD | Sample a / b (nature unknown) | 6 (6) | 2.7-5k |

## Per cancer (patients with >= 2 usable sites, labelled sources only)
| cancer | A447 | pts >= 2 sites | >= 2 usable | + stroma | of which in the 642 | sources |
|---|---|---|---|---|---|---|
| OV | not coherent | 40 | 36 | 36 | 36 | SPECTRUM |
| BRCA | unlisted | 43 | 33 | 33 | 31 | Bassez (time), frozensamples |
| kidney (ccRCC) | KIRC-like | 7 | 5 | 3 | 3 | RCC_5af90777 |
| COAD | not coherent | 8 labelled (+6 unlabelled) | 6 | 6 | 5 | GSE144735, GSE178341 |
| THCA | coherent | 3 labelled (+5 unlabelled) | 3 | 3 | 3 | GSE191288 (GSE184362 unlabelled) |
| LUAD / lung_mixed | coherent | 6 labelled | 5 | 0 | 3 | combined, LuCA, GSE131907 |
| HNSC | not coherent | 5 | 3 | 1 | 0 | GSE181919 |
| PAAD | coherent | 1 | 1 | 1 | 1 | GSE155698 |
| SARC | unlisted | 1 | 1 | 1 | 1 | GSE212527 |
| LIHC | coherent | 4 | 0 | 0 | 0 | GSE125449 |
| STAD, ESCA, CESC | coherent | 0 labelled | - | - | - | STAD: GSE167297, GSE183904 unlabelled only |
| BLCA | not coherent | 0 labelled | - | - | - | GSE293189 unlabelled |

## Caveats and ambiguities
- Primary vs metastasis for Census is inferred from the organ (organ of the cancer = primary); for ovarian cancer the omentum,
  peritoneum, bowel, uterus sites are disseminated disease. "large intestine" / "intestine" / "colon" (and "abdomen") are
  author labels that may be the same anatomical site for one patient; sites are not merged.
- OV and COAD: coherent-cancer status in A447 is "not coherent" (OV weak); BRCA, KIRC-like kidney are not on the user's list.
- The pool holds Pre biopsies only for Bassez (On samples exist locally); sites there are time points, same lesion.
- GSE144735 "border" cells are largely normal-like epithelium; usable counts there are an upper bound on cancer cells.
- RCC: cancer cells are Cell Ontology epithelial / proximal-tubule labels (ccRCC cells in this atlas), unverified; several regions
  have < 50 such cells.
- GSE125449: the second sample per patient comes from a different sequencing set; its anatomical relation is not in the metadata.
- Census counts come from the pseudobulk tables (tumour: compartments), so cells outside the retained compartments are not counted.
- Not found in this check: no patient with metastasis + primary in the pool for HNSC/ESCA/PAAD/STAD/LIHC/CESC with labels.
