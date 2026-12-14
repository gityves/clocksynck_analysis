# Public multi-site human single-cell datasets: inventory (2026-12-14)

Metadata only; no count matrix downloaded. Small cell-annotation tables (< 50 MB) were saved under `downloads/<accession>/` and parsed with `python -I` (scripts `parse_*.py`). Full table: `public_datasets.csv`; spatial: `public_spatial.csv`.
Criterion for "usable site": >= 50 cancer cells AND >= 50 fibroblast + endothelial cells at that site. Cell labels are the authors' (GEO files); patient identity is as given in those files unless flagged.

## Ranked shortlist

| # | Dataset | Accession | Multi-site patients | Status |
|---|---|---|---|---|
| 1 | Ovarian HGSOC, MSK SPECTRUM (Vazquez-Garcia 2022) | GSE180661 (+CELLxGENE) | **36-37 of 41** with >= 2 sites usable (18 with >= 3 supersites; 24 with >= 3 sites) | VERIFIED from the GEO cell table |
| 2 | CRC, synchronous primary + metastasis (Moorman 2025, MSK) | HTAN hta8_crc_moorman_2024; CELLxGENE 1cbfb478 | 31 patients, 83 samples | patient/sample counts from paper text (verified); per-site cells and stroma in open files NOT verified |
| 3 | Gastric adenocarcinoma, primary + LM/PC/ovary | GSE239676 | **16 with primary + met, 17 with >= 2 tumour sites** (of 20) | VERIFIED from GEO meta; no cell-type labels, we must annotate; code mapping P/Li/As/Ov inferred |
| 4 | ccRCC multi-region (Li 2022, Cancer Cell) | CELLxGENE f7cecffa; Mendeley 10.17632/g67bkbnhhg.1 | 12 patients (10 ccRCC), 4 tumour-core regions + interface | from paper/CELLxGENE description; per-region cells NOT verified |
| 5 | Breast primary + paired LN (8 patients) | GSE167036 | **6 of 8** usable | VERIFIED from meta_all |
| 6 | CRC primary + liver met, CD45- and CD45+ sorted | GSE225857 | 6 patients | GEO text; per-site counts NOT verified |
| 7 | CRC tumour core + border | GSE144735 | **4 of 6** usable | VERIFIED from annotation |
| 8 | HCC tumour + PVTT / LN | GSE149614 | **3 of 10** | VERIFIED; low n |

Also viable but small or cancer-only: PDAC primary + liver metastasis GSE263733 (7 patients with >= 50 ductal cells at both sites, but 0 with usable stroma); LUAD Kim 2020 GSE131907 (5 patients cancer-only, 1 with stroma); multi-region liver cancer GSE189903 (7 patients, 3 cores + border each, but only 1,574 malignant cells in total, 2 patients with >= 2 regions at >= 50 cells); PTC GSE184362 (11 patients, 23 specimens; pairing unverified).

## Notes by entry

**1. SPECTRUM (GSE180661).** 41 patients, 276 samples, 929,686 cells; 251,837 cancer cells, 162,078 fibroblasts, 18,531 endothelial cells; all pre-treatment. Sorted fractions (CD45+, CD45-, unsorted): cancer and stroma come from CD45- or unsorted samples. Sites: adnexa, omentum, ascites, bowel, peritoneum, upper quadrant, other. Counts are in `matrix.h5` (32.6 GB) plus `GEO_cells.tsv.gz` (42.7 MB); CELLxGENE has lighter per-lineage h5ad (epithelial 210k, all 927k). Ascites is one of the sites; exclude it for a solid-tumour question. Numbers: `parse_spectrum.py`.

**2. Moorman CRC.** Matched trios (normal, primary, metastasis; metastases: 29 liver, peritoneum, lung, chest wall) from 31 MSS patients, 83 scRNA-seq samples; epithelial, stromal and immune compartments were partitioned in the paper, so stroma exists in the full data. Open processed matrices via the HTAN portal (level 3-4); raw on dbGaP. The CELLxGENE copy is epithelial-only objects (unverified for stroma). 22/31 chemotherapy-treated. Best on design after SPECTRUM; confirm the stromal matrix is open before relying on it.

**3. GSE239676.** 20 tumour patients, cell matrix 0.98 GB, raw not provided. GEO meta has Sample/Patient/Tissue only, with no cell types. Sample titles are PRI, LM, PC, OV, N, PB, PBMC.

**4. Li ccRCC.** Same-tumour regions, which is the cleanest "several regions of one tumour" design among scRNA sets with stroma, but I did not check how many cells per region; a CELLxGENE h5ad metadata read is needed. Raw is EGA (controlled).

**5. GSE167036.** 8 patients; patient 4 has no stroma in either site, patient 3 has < 50 cancer cells in LN. LN "Epithelial Cells" assumed to be metastatic carcinoma (labels by the authors).

## Not suitable (verified)
- GSE164522 (CRC liver met): CD45+ only.
- GSE123902 (Laughney LUAD): 17 samples from 17 donors, one site each.
- GSE132465 (SMC CRC): tumour + normal only. GSE160269 (ESCC): one tumour per patient. GSE147082: omentum only. GSE203612 (pan-cancer): one sample per tumour.
- HNSC Puram (GSE103322): 18 patients, 5 matched primary + LN pairs per the paper (not verified on the GEO page), Smart-seq2 TPM only, ~330 cells per patient: weak.
- Cervical: no multi-site scRNA set found; melanoma (GSE325624, 2026): 6 samples probably unmatched; no multi-site melanoma set with stroma located.

## Pre/post-treatment, same patient (lower priority)
GSE165897 (ovarian HGSOC, 11 patients, naive vs post-NACT pairs, sites omentum/peritoneum/mesentery per sample titles; some pairs change site; raw EGA). Others not searched.

## Spatial (whole-transcriptome), `public_spatial.csv`
GSE281759 (HCC, multi-sector Visium, 4 patients, 17 samples; GEO text), Li 2022 kidney Visium (CELLxGENE lists 16 Visium datasets), GSE253080 (GBM, 3 patients, 16 samples), GSE190811 / GSE225600 (breast primary + LN Visium), HTAPP metastatic breast Slide-seq (15 mets; low depth). Mathur GBM (10 patients, 103 samples) accession not located (search snippet only).

## Verification status
Verified on the GEO / CELLxGENE API pages or by parsing the annotation tables: all rows marked "VERIFIED" in the CSV (GSE180661, GSE131907, GSE149614, GSE144735, GSE167036, GSE263733, GSE189903, GSE239676 meta, plus GEO text design lines for the others).
Only from abstract/search snippet or memory (unverified): Puram LN pairs, Zhang/Park PDAC, Darmanis glioma, Quah HNSC (no accession found), first authors/journals left blank where not confirmed, the Moorman per-site cell counts, ccRCC per-region cell counts, HTAPP multi-biopsy patients, GSE184362 pairing, Mathur accession.
Caveat on cell types: patient IDs in Kim 2020 inferred from trailing sample numbers; "cancer" = authors' epithelial/malignant/ductal/hepatocyte labels, which can include non-malignant epithelium (HCC "Hepatocyte", breast LN "Epithelial Cells").
