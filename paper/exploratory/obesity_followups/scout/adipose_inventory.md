# Human adipose (and muscle) sc/snRNA-seq inventory for adipocyte-vs-stroma coupling x BMI

Scout date 2026-12-21. READ-ONLY: metadata only (CELLxGENE Discover API, GEO series text, GSE176171 cell metadata 28 MB, GSE342773 cell metadata 0.9 MB, Europe PMC full texts). No expression statistic computed. Nothing downloaded to $SCCC_DATA. Counts below of cells per sample/cell type are from metadata tables. "(unverified)" = from web-search snippets or memory, not checked in a primary source.

## Bottom line
- No public adipose snRNA-seq dataset reaches ~30 donors with per-donor BMI, adipocytes and >= 2 stromal-vascular compartments, as open per-donor data. The largest per-donor, open, annotated set is Emont 2022 snRNA-seq: 13 donors (12 with >= 100 nuclei each of adipocytes, ASPC and endothelium in at least one depot; 16 depot-samples also have >= 100 mural nuclei), BMI 22-49 with a gap between 25.3 and 33.2.
- The only dataset with >= 30 donors incl. lean and obese is Emont + Nature 2025 "Selective remodelling" (GSE295708 / SCP3116): 24 lean + 25 obese (paired post weight loss) donors, snRNA-seq, SAT, but nuclei of 4-5 donors were POOLED per library and donors were recovered by genotype. GEO raw has no donor labels; donor ID and BMI must come from the SCP3116 object / GitHub metadata (unverified that they are public). Lean (BMI < 26) vs obese (BMI > 35) only, no overweight, and sample = pool in GEO (18 libraries). Best candidate if the SCP object carries donor ID.
- Realistic combined ceiling: Emont 13 + Nature2025 49 (if donor-resolved) + GSE342773 21 (VAT, 3 groups) + Lazarescu 15 = about 100 donors, but different depots, cohorts, protocols; batch and cohort confound BMI. Each donor has one sampling time of unknown clock time (surgery, morning-ish, not recorded in any of them).

## Already on disk
`$SCCC_DATA` contains only `adipose_timed/GSE104674` and `muscle_timed/GSE108539` (timed bulk, not these). None of the candidates below is on disk (grep of folder names for adip/fat/emont/massier/muscle/GSE176171/SCP1376: no hit besides these).

## Candidates

### 1. Emont et al. 2022 Nature (GSE176171, GSE176067 SVF; SCP1376; CELLxGENE collection fe0e718d-2ee9-42cc-894b-0b490f437dfd)
- Tech: snRNA-seq 10x 3' v3 (137,684 nuclei, 13 donors, SAT + omental VAT) plus Drop-seq scRNA-seq of SVF (28,465 cells, 9 donors, SAT only, no adipocytes). Human total 166,149 cells, 22 donors, 60 biosamples (verified from GSE176171_cell_metadata.tsv.gz).
- Per-donor BMI: YES in GEO sample characteristics and the cell metadata (`bmi`, `bmi__group`), also age, sex. BMI is per donor; all donors female except 3 males (UP1010, UP1018, EPI266).
- snRNA donors (13): BMI 22.15, 23.96, 24.27 (lean, 3), 25.3 (overweight, 1; TP04 SAT only), 30.04 (EPI253 OAT, tiny), 33.2, 34.53 (obese BMI 30-35, 2), 42.7, 42.8, 43.1, 43.2, 45.7, 48.7 (>= 42, 6). SVF Drop-seq donors (9): BMI 20-36 (mostly lean/overweight, 20, 23, 25, 26, 26, 32, 36, 23, 26) but no adipocytes, different technology, so only a separate stromal reference.
- Annotated types per nucleus: adipocyte, ASPC, endothelial, LEC, SMC, pericyte, mesothelium (VAT only), macrophage, T, etc. Counts: 12 donors have >= 100 adipocyte, ASPC and endothelial nuclei in >= 1 depot sample; with >= 100 SMC+pericyte as well, 16 samples (about 11 donors). Median adipocyte nuclei per sample about 1,000; ASPC about 1,400; endothelium about 470 (range 5-1,775). Several SAT samples are thin (UP1005 SAT: 104 adipocytes, 68 endothelial).
- Caveats: `donor_id` in the metadata is inconsistent for SAT samples 253-256 (labelled TP01, but BMI matches EPI253-256; use biosample id). OAT 01-1 and 01-2 are replicates of one donor. Sampling time of day not recorded (unverified for dbGaP). Raw reads in dbGaP; processed counts open.
- Size: GSE176171_Hs10X.counts.mtx.gz 774 MB (human 10x), cell metadata 28 MB, RAW.tar 943 MB. CELLxGENE h5ad: full atlas 1.32 GB, with adipocyte 0.32 GB, vascular 0.16 GB, ASPC 0.36 GB.
- On disk: no.

### 2. Nature 2025, "Selective remodelling of the adipose niche in obesity and weight loss" (GSE295708 snRNA; GSE295862 Xenium; SCP3116 integrated object; PMC12367556)
- Tech: snRNA-seq 10x, abdominal SAT; 24 lean (BMI < 26) donors, 25 obese (BMI > 35) donors paired before and after weight loss (>= 5 months, 13-33% loss), integrated with 13 Emont samples; 145,452 nuclei in 74 primary + 13 Emont samples (portal), 171,247 cells / 70 people in the abstract.
- Design: nuclei from 4-5 donors pooled per library (6 pools per group, 18 libraries in GEO), donors assigned by genotype (SNP array in blood). Fasted, overnight (molecular phenotyping), surgical biopsies (no clock time given).
- Per-donor BMI: in the paper's Extended Data Table 1 and probably the portal metadata or the authors' GitHub (not verified publicly). GEO samples carry only pool-level labels (disease state). So donor-resolved per-donor pseudobulks need the SCP3116 metadata (unverified). Nuclei per donor about 2,000 (145k/74 samples; unverified distribution; adipocyte and mural counts per donor unverified).
- Annotations: adipocytes, ASPC, endothelial, mural, immune (paper-level; unverified per donor).
- Size: GSE295708_RAW.tar 2.6 GB (raw per-pool matrices); SCP3116 sparse object (size unknown, requires Terra/SCP sign-in).
- On disk: no.
- Verdict: potentially the largest (about 49 + 24 post-WL donors), but bimodal BMI (lean < 26 vs > 35), no overweight; needs the donor-resolved object.

### 3. GSE342773, Korean visceral adipose, THBS1 paper (Nat Commun 2026, PMC13710749)
- Tech: snRNA-seq 10x of snap-frozen VAT; 21 donors (Lean BMI < 23 n=8 kidney donors; Ob BMI >= 30 n=5; Ob-DM n=8). 80,590 nuclei in public metadata (about 3,800 per donor, range 788-8,828; per donor in `patient` column: Lean1-8, OB1-5, OB_DM1-8). 11 channels, 4 single-donor, 7 pooled with Souporcell demux (already resolved in metadata).
- Per-donor BMI: NOT in public metadata (only group; thresholds); exact BMI maybe in the Supplementary clinical table (unverified). Metadata columns: barcode, patient, sex, nCount, nFeature; no cell-type labels, so compartments would need our own annotation.
- Adipocytes and stroma present (paper reports ASC and adipocyte subpopulations; per-donor counts not checked). Sampling time unknown; single depot (VAT). Population homogeneous (Korean).
- Size: matrix.mtx.gz 334 MB, metadata 0.9 MB, bulk FPKM etc. Public from 2026-08-14. On disk: no.
- Verdict: 21 donors, three groups only (BMI as class); smallest effort to obtain.

### 4. Lazarescu et al. 2024 Nat Genet (CELLxGENE ba84c7ba-8d8c-4720-a76e-3ee37dc89f0b; SCP1903)
- snRNA-seq 10x 3' v3, own cohort: 10 VAT donors + 5 SAT donors (3382,3384,3387,3399,3427 give both depots; 3313,3350,3357,3431,4263 VAT only), mostly high BMI ("most donors high BMI" per summary, unverified); plus Emont integrated. VAT all-cells object 83,731 nuclei (about 8,000 per donor), SAT all-cells 37,879 (about 7,600 per donor). Per-donor BMI: not in CELLxGENE list (obs not downloaded); in paper (unverified). Lean/obese per SCP1903 description, not verified.
- Sizes: VAT all 0.76 GB, SAT all 0.37 GB (h5ad). Not on disk. Only 10 donors: too few alone.

### 5. Massier et al. 2023 Nat Commun (GSE225700, Mendeley y3pxvr4xbf; PRJNA937185)
- Meta-analysis of 401,320 cells/nuclei, 103 samples, 83 donors, BMI 17-55 (abstract of figure legend, from search; not checked in paper). The NEW snRNA-seq data (GSE225700) are only 9 GEO samples: Cohort_1 SAT (1 sample), Cohort_2 SAT (2 subjects), Cohort_3 SAT (1), Cohort_4 OAT (5 subjects). Cohorts 1 and 3 appear to be single samples (likely pooled or multiplexed, unverified). No BMI in GEO characteristics. The 83-donor claim rests mostly on re-used public data (Emont, Hildreth, Vijay, Bäckdahl, others), mixing sc (SVF) and sn. The integrated, annotated object in Source Data / Mendeley (CellRanger filtered matrices) was not checked (unverified for per-donor BMI).
- Verdict: not an independent donor-rich snRNA set; its integrated object might provide harmonised BMI (check supplementary table 1). Size of Mendeley files unknown. Not on disk.

### 6. Hildreth 2021 Nat Immunol (GSE155960, GSE156110)
- scRNA-seq 10x of CD45+ and CD45- SVF fractions, 82,577 cells (BMI range and donor number not retrieved; unverified, probably ~20-25 donors). No adipocytes (SVF, no nuclei). Cannot read adipocytes, so useless for the planned design except as stromal reference. Not on disk.

### 7. Vijay 2020 (Nat Metab), Bäckdahl 2021
- Not retrievable in this scout. Vijay: scRNA-seq of SAT SVF (+ some mature adipocyte-fraction work), donors and BMI range (unverified). Bäckdahl: spatial transcriptomics (spot-based, not single-cell). Treated as not suitable.

### 8. Other adipose, new
- CELLxGENE collection 6b701826 (Nat Commun 2026, 22 integrated samples, 19 donors with coded IDs, SAT + VAT snRNA 10x v3, 65,668 nuclei, 0.99 GB; mostly high BMI per preprint summary) 19 donors, per-donor BMI in obs unchecked.
- Tabula Sapiens (e5f58829) adipose: few donors. Human Cell Landscape: microwell-seq, not suitable.
- ASPC-only or in vitro (b1912131): not relevant.
- Not found: any public SAT biopsy cohort with >= 30 donors of continuous BMI and donor-resolved pseudobulks of adipocytes (unverified: could exist in dbGaP/EGA, e.g. FUSION-like cohorts).

### 9. Skeletal muscle (secondary)
- Kedlian/Lai 2024 Nat Aging "Human skeletal muscle ageing atlas" (CELLxGENE 2d40e6a7; E-MTAB-13874; muscleageingcellatlas.org): intercostal muscle, 17 donors, sc and sn together, ages about 20-75; 183,161 cells/nuclei (1.18 GB); myofibre (nuclei) dataset has 13 donors, endothelium + SMC 12 donors, fibroblasts 12 donors. BMI not in the CELLxGENE donor list; donors mostly deceased/organ donors (suffix B/C/BR); not an obesity cohort. Muscle is a usable design for age, not BMI.
- Lai et al. 2024 Nature (multimodal ageing muscle atlas): 31 participants (per search, unverified accession and BMI).
- Perez 2022 Aging (Buck Institute): snRNA-seq 17 donors (young, old, sarcopenic), bulk 72; accession not found (HCA project fc381e70-df1b-407d-8131-52ab523270bd lists no GEO series); no obesity focus.
- FUSION Tissue Biopsy Study (Varshney / iScience 2026 PMC13635265, dbGaP phs001048.v4.p1): vastus lateralis snRNA-seq of 263 (or 287 per a news item) Finnish individuals, BMI mean 27.7 +/- 4.2, with HOMA-IR; 168,309 nuclei (about 640 per donor, so thin for stromal compartments, which are rare in muscle); CONTROLLED ACCESS (dbGaP). Largest donor number but needs access request (outward-facing: ask user first), and low stroma nuclei per donor.
- Whytock et al. (full-length snRNA-seq, insulin resistance, clamps; preprint): accession and donor count not retrieved (unverified).
- GTEx snRNA (Eraslan 2022; CELLxGENE a3ffde6c; 16 donors, 8 tissues incl. skeletal muscle; adipose not among them per memory, unverified): per-donor BMI only via controlled GTEx phenotypes; muscle 1 sample per donor, few nuclei.
- Obese vs lean muscle snRNA-seq in the open: none found.

## Ranked short list
1. Emont 2022 snRNA (GSE176171): open, per-donor BMI, annotated; 13 donors (12 usable), 22-49 BMI with gap 25-33, two depots (VAT 9-10 donors, SAT 10-11). Below 30 donors; a feasible pilot, and bridge to dataset 2.
2. Nature 2025 weight-loss atlas (GSE295708 + SCP3116): potential 24 lean + 25 obese donors (+ 24 post-WL, same donors), SAT, fasting; donor resolved only via genotype in the portal object; GEO libraries are pools. Check donor_id/BMI in the SCP3116 object or authors' GitHub before registering. Bimodal BMI.
3. GSE342773 (Korean VAT): 21 donors (Lean 8 / Ob 5 / Ob-DM 8), donor labels in public metadata, no cell types or exact BMI; about 3,800 nuclei per donor.
4. Lazarescu 2024 (10 VAT + 5 SAT donors, about 8,000 nuclei per donor, CELLxGENE): good depth, too few donors alone; could be pooled with Emont (they co-integrated).
5. FUSION muscle (263 donors, BMI, dbGaP controlled): only large donor set with BMI, but controlled access, thin stroma; Kedlian muscle (13-17 donors, no BMI) is the open muscle fallback.

None reaches about 30 donors as open, donor-resolved, BMI-annotated data with adipocytes and stroma, except possibly #2 pending the donor-resolved object (verify first), or the union of #1 + #3 + #4 (about 49 donors, three cohorts, two depots, BMI as heterogeneous classes; cohort and depot would confound BMI).

## Verified sources
- CELLxGENE Discover API collections (2026-12-21), collection ids above.
- GEO series text: GSE176171, GSE176067, GSE225700, GSE295708, GSE342773; cell metadata GSE176171 and GSE342773.
- Europe PMC full text: PMC12367556 (Nature 2025), PMC13710749 (THBS1), PMC13635265 (FUSION).
