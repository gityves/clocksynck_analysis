# Independent single-cell tumour sets for an A488-style replication (inventory only; no clock statistic computed, nothing downloaded)

## A488 for comparison
- Units: A486 random half-splits of each patient's cells (build `paper/exploratory/A486_cell_synchrony/scripts/build.py`, caches
  `A486_cell_synchrony/output/cache/half_<source>.parquet` + `_patients.csv`). Per patient x unit x half: genome-wide summed counts, cells, depth.
  `a486.load` keeps patients with >= 50 cells in each half, cancers with >= 10 patients, and requires the 14 clock genes. Cancer unit = tumour epithelial
  cells by marker rule, restricted to cells called malignant where stored CNV calls exist (`a423.stored_calls`, `cnv/`, `cnv_a149/`); fibroblast = positive control
  (leave-fibroblasts-out host); host = A441 posterior over the patient's stromal anchor compartments (fibroblast, endothelial, mural), `a441.host_states`.
  Patients = A441 pool (`A401_cancer_timekeeping/output/a441/cache/donors.csv`, 642 patients, 67 sources, id-dedup in `dedup.csv` / `excluded.csv`)
  whose source has cell-level files loadable by the A423 loaders (A388 cohorts and GEO builds). 44 sources contribute.
- Recount from the caches (counts only): **387 patients, 14 cancers** (matches the registered A488: cancer cells 14 / 387; fibroblast control 10 cancers / 238 patients;
  my unfiltered recount gives 260 patients with >= 50 fibroblasts per half before the >= 10 patients per cancer rule).
  BRCA 19, CESC 20, COAD 59, ESCA 65, HNSC 13, KIRC 19, LIHC 13, LUAD 25, OV 44, PAAD 33, PRAD 15, STAD 26, THCA 10, lung_mixed 26.
  Largest sources: GSE160269 (ESCA 49), SRP329496 (OV 38), GSE178341 (COAD 26), GSE207493 (KIRC 19), GSE202051 (PAAD 18), GSE183904 (STAD 18).
- A489 (`scripts/a489.py`): the 255 A441 patients without half-splits, used as pseudobulks (Census, Wu/Pal, Bassez; BRCA 88, LUAD 43, PRAD 24, fibroblasts 112).
  `a423.py` NOT_SPLIT = GSE176078 and GSE161529 ("bespoke loader (not split)"), GSE212527 (no epithelial compartment); Census sources and Bassez were pseudobulk-only. Fibroblast
  control failed (programme vs clock 0.044, companion q95 0.212) although A492 showed the fibroblast clock itself is strong (C 0.718): attributed (not proven) to
  source differences in programme genes; A489 had only same-sample (not cross-half) readouts, so its noise differs from A488.

## Candidates
Counts: n_unit_ok = >= 100 cancer-labelled cells (about 50 per half), >= 2 stromal classes (fibroblast / endothelial / mural) with >= 50 cells; n_fib_ok = also >= 100 fibroblasts.
From `A441 cache` n_cells (pool patients) or `a426/build` pseudobulk counts (non-pool). Full table: `inventory_independent.csv`.

| study | cancer | n_unit_ok / n_fib_ok | cell-level on disk | malignant calls | independence |
|---|---|---|---|---|---|
| Bassez 2021 (3CA copy) | BRCA | 26 / 25 (Pre only) | yes, mtx | author labels | no A488 overlap; A489 pseudobulk source |
| Wu 2021 GSE176078 | BRCA | 11 / 10 | yes, mtx | author + inferCNV | no A488 overlap; A489 source |
| Pal 2021 GSE161529 | BRCA | 8 / 6 | yes, 10x dirs | author inferCNV | no A488 overlap; A489 source |
| Navin TNBC (CELLxGENE) | BRCA | 20 / 12 | yes, h5ad | author labels | not in A441 pool; id check only |
| GSE167036 | BRCA | 6 / 6 (2 stromal classes) | yes, mtx | epithelial label only | not in pool; used by A494 |
| GSE312983 (snRNA) | COAD | 112 / 82 | yes, per-sample h5 | none (marker; CNV computable) | new study; nuclei chemistry |
| CRC atlas CELLxGENE | COAD | 46 / 39 | NO (pseudobulk; remote re-read) | author labels | id-level only; Joanito may reuse cohorts |
| Census prostate (24), LuCA, combined lung, others | PRAD, LUAD, LUSC | 24 / 10 (PRAD); 16 / 9 (LUAD LuCA); 10 / 9 (combined); ... | NO (Census S3) | author labels | A489 pseudobulk sources |
| GSE212527 | SARC | 4 / 4 | yes | author labels | cancer cells mesenchymal |

Estimated replication size (patients with unit ok / with fibroblast control), by cancer, using only cell-level files already on disk:
- BRCA: about 71 / 59 (Bassez 26, Wu 11, Pal 8, Navin 20, GSE167036 6) vs A488's 19. Wu/Pal/Bassez are the A489 failures, so a cross-half readout with
  genome-wide counts is the real test of whether A489's failure was source- or readout-driven. Possible shared patients between Navin and Wu/Pal/Bassez not verified.
- COAD: up to 112 / 82 (GSE312983, snRNA, marker epithelium without CNV calls) plus 46 / 39 (atlas, requires remote re-read); A488 has 59.
- LUAD / LUSC / PRAD / OV (Census only): about 24 PRAD, 16 + 10 LUAD, 5 LUSC patients but need Census cell-level extraction (network).
- SARC 4. Nothing independent for ESCA, HNSC, STAD, PAAD, CESC, KIRC, LIHC, THCA, OV beyond A488's own patients (SRP327758 is a copy of GSE160269).
- Excluded: SRP327758 (same study as A488's ESCA), GSE239676 (8,630 genes, no fibroblast markers), GBmap (no fibroblasts), Smart-seq2 melanoma/HNSC (no host), immune-only sets,
  liposarcoma SRP414286 (17 patients, no cancer-cell call), CAF-sorted GSE183219.

## Caveats
- Counts are not half-split counts; the realised number depends on the coin (needs >= 50 per half) and on CNV-based malignant calls, which cut cancer cells where `a423.stored_calls` exist.
- In half-split sources, pool patients missing from A488 failed the half-cell thresholds under the marker/CNV rule (e.g. GSE236696, GSE281736, GSE271690), so they do not count as candidates despite pool n_cells.
- Same study, other patients (A426 R1 patients of GSE164789, GSE181294, GSE270680, GSE294300, Qian2020_CRC) are independent patients but not an independent platform; most have no malignant call (`no_malignant_ge50`), about 10-15 patients in all.
- GTEx/controlled data not involved.

## Files relied on
paper/docs/results_preliminary.md (A488, A489, A492); paper/exploratory/A488_cancer_outputs/scripts/{a488,a489}.py; paper/exploratory/A486_cell_synchrony/scripts/{build,a486}.py and output/cache/half_*_patients.csv;
paper/exploratory/A401_cancer_timekeeping/output/a441/cache/{donors,dedup,excluded,dropped}.csv, anchors.parquet, mal_*.parquet (n_cells only);
paper/exploratory/A401_cancer_timekeeping/output/a426/build/{patients,sources,inventory_patients_not_in_A403}.csv; paper/exploratory/A401_cancer_timekeeping/scripts/{a423,a426_data}.py;
paper/common/datasets/INDEX_natexp_cancer.md; $SCCC_DATA/{crc_atlas_cxg,navin_tnbc_cxg,gse312983,tumour_sites,sc_breast_er,bassez2021_3ca,tnbc_zhang2025,inventory}/PROVENANCE.md and pseudobulk/donors tables.
