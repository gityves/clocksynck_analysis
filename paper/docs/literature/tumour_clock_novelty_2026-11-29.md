# Tumour clock novelty check (literature search, 2026-11-29)

Method: WebSearch (standard and extended) plus WebFetch of landing pages and PMC/bioRxiv full text. Every entry below has a DOI or URL that appeared in a search result or fetched page.
Access caveats: PubMed pages returned only a cookie notice; the Nature Immunology commentary (s41590-024-01874-1) and Damato et al. (Cancer Cell) were not readable (paywall/redirect or size limit), so Damato is described from the bioRxiv preprint listing and university press pages. Several fetched pages were truncated at 100k characters, so the later sections of PMC/bioRxiv papers (supplements, discussion) were not read. Items marked [UNSURE] rest on search snippets only. I did not find a paper by "Grabe 2024" on tumour clocks; the nearest 2024 tool paper is TimeTeller (Vlachou et al.); this attribution of the user's reference is not confirmed.

## Q1. Single-cell or spatial studies of clock genes in tumours: malignant vs stroma

| First author | Year | Journal | DOI / URL | Design | Main claim | Relevance |
|---|---|---|---|---|---|---|
| Qin | 2026 | Int J Surg 112(2):4291 | 10.1097/js9.0000000000003848 (via Europe PMC record of PMID 41202314) | Human, pan-cancer scRNA-seq, 15 TISCH datasets, scored circadian-gene activity; TCGA/GTEx prognosis | Endothelial cells have consistently high "circadian" scores; a 101-gene endothelial signature predicts poor prognosis | Cell-type resolved, but a gene-set score, not rhythm/phase or host reference; no cancer-vs-stroma coupling test |
| (NONO study; authors not seen) | 2025 | Biomarker Research (Springer) | https://link.springer.com/article/10.1186/s40364-025-00852-5 ; PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC12577322/ | Human CRC scRNA-seq GSE200997 (16 samples, left vs right) | Tumour cells of right-sided CRC have higher "circadian disruption score"; NONO+ tumour cells couple to fibroblasts | Closest single-cell tumour/stroma clock paper; scores disruption in tumour cells only |
| (MDPI HCC study; authors not seen) | 2026 | Biomedicines 14(3):645 | https://www.mdpi.com/2227-9059/14/3/645 | Human HCC, scRNA-seq GSE151530, clock-gene expression across cell types incl. CAFs | Clock-gene subtyping; NONO enriched in fibroblast/endothelial cells | Expression mapping per cell type, no rhythm inference [UNSURE: snippet only] |
| Shaashua | 2020 | Front Cell Dev Biol 8:587697 | 10.3389/fcell.2020.587697 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC7573548 | Mouse (Per1/Per2 KO), MC38 and E0771 models | Stromal Per2 (not Per1) needed for tumour growth/metastasis; reduced CAF infiltration; possibly clock-independent | Stroma clock gene matters functionally (mouse) |
| Broadberry | 2018 | Breast Cancer Res 20:125 | 10.1186/s13058-018-1053-4 | Human, matched tumour/normal breast, Per2::Luc in primary epithelial cells (3 patients), qPCR (8), AFM stiffness (5) | Epithelial rhythms suppressed in tumours; stroma stiffer; hypothesis that stiffness dampens clock | Tumour epithelium vs stroma contrast, but stromal clock not measured |
| (spatial, cell-cycle only) | 2025 | bioRxiv | https://www.biorxiv.org/content/10.64898/2025.11.28.691200.full.pdf | Public spatial transcriptomics, melanoma/breast/lung | Cell-cycle states mapped in situ | Methodological analogue only; no clock |

Verdict: No single-cell or spatial study reports clock phase, amplitude or rhythm separately for malignant cells vs CAFs/endothelium/immune cells against a host reference. Existing single-cell work scores clock gene sets per cell type (endothelium high; right-sided CRC tumour cells "disrupted") and cannot say whether stroma keeps the host's time. No spatial clock study found.

## Q2. Tumour clock vs the patient's normal tissue or body time

| First author | Year | Journal | DOI / URL | Design | Main claim | Relevance |
|---|---|---|---|---|---|---|
| Shilts | 2018 | PeerJ 6:e4327 | 10.7717/peerj.4327 | Human, 20 datasets (12 TCGA types, 8 GEO), clock correlation distance, dCCD vs non-tumour | Clock-gene co-expression consistently perturbed in tumours; dCCD correlates with purity (rho 0.67, P 0.059 across types) | Anchor; authors speculate stromal/immune clocks may be normal but do not test it |
| Schwartz | 2023 | PLoS Genet 19:e1010770 | 10.1371/journal.pgen.1010770 | Human TCGA/CPTAC 50 normal vs 318 PDAC; CYCLOPS; mouse and KPC cells | Attenuated clock in PDAC; CYCLOPS cannot reorder tumours | Tumour vs normal at population level |
| Ananthasubramaniam | 2025 | PLoS Biol 23:e3003196 (COFE) | 10.1371/journal.pbio.3003196 ; PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC12136439/ | TCGA, 11 adenocarcinomas, >250 each; matched healthy tissue only for a small fraction | Tumours show rhythmic gene programs; core clock disrupted but recognisable; tumour-vs-healthy predicted time differences nearly random ("no fixed timing relationship"); cell cycle synchronised with tumour clock | Closest to tumour-host uncoupling; population-level, bulk, no cell-type split, time labels full-cycle despite daytime sampling (authors flag this) |
| Vasilyev | 2026 (preprint) | bioRxiv | 10.64898/2026.03.15.711880 ; https://www.biorxiv.org/content/10.64898/2026.03.15.711880v1.full | Human, 1,286 early breast cancers, 6 cohorts, TimeTeller; 108 with collection time | Most tumours retain functional clocks; estimated phase uncorrelated with sampling time (tumour clock desynchronised from external time); higher clock function associated with worse survival | Direct hit for a tumour-wide clock desynchronised from clock time (bulk); no host/normal comparison per patient; not peer reviewed |
| Vlachou | 2024 | PLoS Comput Biol | 10.1371/journal.pcbi.1011779 | TimeTeller method; mouse, baboon, human | Single-sample clock function; theta higher in oral cancer than normal mucosa | Method anchor |
| Damato | 2025 | Cancer Cell 43(1) | https://www.biorxiv.org/content/10.1101/2024.05.03.592418.full.pdf ; https://source.washu.edu/2024/12/brain-tumors-hijack-circadian-clock-to-grow | Mouse and human GBM models (in vitro/in vivo), TCGA survival | Tumour rhythms entrain to host via glucocorticoid signalling; blocking daily glucocorticoids desynchronises tumour from host and slows growth | Opposite of "decoupled": tumour clocks follow the host (GBM, mouse). Full text not read |
| Chun | 2022 | Sci Adv 8:eabo2389 | 10.1126/sciadv.abo2389 | Human CRC: clock-gene correlations in tumour vs surrounding normal; 7 matched PDO pairs | Correlation structure present in normal tissue, abolished in tumour from the same patients | Patient-matched tumour/normal at bulk level |

Verdict: Bulk, population-level evidence that tumour clocks are perturbed, and two recent papers (COFE, TimeTeller breast preprint) arguing that tumour clock phase is not locked to healthy tissue or clock time. None uses the same patient's other tissues or a per-donor host reference, none separates cancer cells from stroma, and COFE/TimeTeller are bulk-inference. Damato shows entrainment to the host in GBM models, so the literature is split.

## Q3. Autonomous but desynchronised clocks in patient tumour cultures

| First author | Year | Journal | DOI / URL | Design | Main claim | Relevance |
|---|---|---|---|---|---|---|
| Chun | 2022 | Sci Adv | 10.1126/sciadv.abo2389 | 7 matched normal/tumour colon PDO pairs, Bmal1-luc, dexamethasone-synchronised, 72 h | Normal PDOs rhythmic; tumour PDOs arrhythmic or abnormal period, lower amplitude | Strongest human evidence of loss of autonomous rhythm (not coherent desynchrony) |
| Broadberry | 2018 | Breast Cancer Res | 10.1186/s13058-018-1053-4 | Per2::Luc in primary mammary epithelial cells, 3 patients | Tumour epithelium low-amplitude, unsustained | n = 3 |
| Damato | 2025 | Cancer Cell | https://www.biorxiv.org/content/10.1101/2024.05.03.592418.full.pdf | Human GBM models with intrinsic rhythms | Intrinsic rhythms exist and entrain to GCs | Rhythmic autonomous clock in GBM lines [UNSURE: patient-derived status not checked] |
| (authors not seen) | 2010 [UNSURE] | Commun Integr Biol | https://www.tandfonline.com/doi/full/10.4161/cib.3.6.12841 | Tumour-driven cell line | Circadian and cell cycles disconnected | Cell line, not patient [UNSURE authors] |

Verdict: Patient-derived organoid or primary cultures (CRC n = 7, breast n = 3) mostly show lost or weak rhythms, not a coherent clock running out of phase with the donor. Because cultures are synchronised in vitro, they cannot show host desynchrony. No patient explant study of tumour clock phase against the donor found.

## Q4. PER1 down in cancer, methylation, NR3C1 / glucocorticoids

| First author | Year | Journal | DOI / URL | Design | Main claim | Relevance |
|---|---|---|---|---|---|---|
| Wu | 2019 | Front Immunol 10:2451 | 10.3389/fimmu.2019.02451 ; https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6821711/ | TCGA, 11 types with matched normal | PER1/2/3, CRY1/2 consistently down; driven by heterozygous deletion | Pan-cancer PER1 loss, copy number not methylation |
| (Translational Medicine study; authors not seen) | 2019 | J Transl Med | https://translational-medicine.biomedcentral.com/track/pdf/10.1186/s12967-019-1880-9 | 21 TCGA types, n = 18,484 | PER1-3 grouped as "ClockLoss"; down in many types, worse survival in five | [UNSURE: snippet only] |
| (PER3 pan-cancer; authors not seen) | 2024 | Clin Epigenetics | https://link.springer.com/article/10.1186/s13148-024-01760-5 | Pan-cancer methylation | PER3 promoter hypermethylation in 11 types | PER3 only; no PER1 methylation paper found |
| (PER1 breast; authors not seen) | 2021 | Int J Gen Med | https://www.tandfonline.com/doi/full/10.2147/IJGM.S328184 | Human breast tissue, cell lines | PER1 low in tumour; HDAC inhibitor raised it, 5-azaC did not | Argues against methylation as main mechanism (single study) |
| Shen | 2020 | Ann Transl Med 8:1416 | 10.21037/atm-20-3650 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC7723561 | TCGA, 11 matched types, 25 dexamethasone-response genes | Dex-responsive genes mostly down in tumours (61 down, 35 up), partly CNV; NR3C1 result only in an unread supplement | Closest to tumour-wide loss of GC response; bulk, no stroma split, no clock link |
| Damato | 2025 | Cancer Cell | bioRxiv link above | GBM | GR signalling synchronises tumour clock; high GR expression, worse survival (TCGA) | GC-clock link in GBM |
| (prostate CAF GR) | 2023 | [UNSURE] | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10798901/ | Prostate fibroblasts, in vitro | GC treatment changes GR signalling and CAF phenotype | GR active in CAFs, not loss |

Verdict: PER1 downregulation in many tumour types is well documented (mostly copy loss and histone repression; methylation evidence is thin for PER1, present for PER3). Glucocorticoid response genes are broadly down in bulk tumours (Shen 2020), but nothing separates stroma from cancer cells, and PER1 (a glucocorticoid-inducible gene) as a readout of tumour-wide GC loss was not found in the literature.

## Q5. Colorectal cancer: malignant vs normal epithelium, APC/Wnt/MYC

| First author | Year | Journal | DOI / URL | Design | Main claim | Relevance |
|---|---|---|---|---|---|---|
| Chun | 2022 | Sci Adv | 10.1126/sciadv.abo2389 | Mouse organoids, 7 human PDO pairs, TCGA | Clock disruption speeds Apc LOH, Wnt, c-Myc; human tumours lose clock correlations; low clock-Wnt covariance, worse survival (P 0.0032) | Central CRC paper; mechanism mouse-based |
| Altman | 2015 | Cell Metab (volume per snippet) | https://pure.johnshopkins.edu/en/publications/myc-disrupts-the-circadian-clock-and-metabolism-in-cancer-cells-4/ | Cell lines | MYC/N-MYC disrupt clock via REV-ERBa | MYC to clock direction |
| (authors not seen; likely Shostak) | 2016 [UNSURE] | Nat Commun | https://www.nature.com/articles/ncomms11807 | U2OS cells | MYC-MIZ1 represses BMAL1/CLOCK/NPAS2 [UNSURE: attribution from snippet] | Disagrees with Altman on mechanism |
| (ddPCR CRC) | 2019 | Cancer Invest 37 | 10.1080/07357907.2019.1571079 | 16 patients, tumour vs paired mucosa | PER1 and PER3 lower in tumour | PER1 down in CRC |
| (CRC liver metastases) | 2016 | Tumour Biol | https://link.springer.com/article/10.1007/s13277-016-5231-7 | Human | Clock gene expression disrupted in metastases | [UNSURE: not read] |

Verdict: Tumour epithelium losing rhythmicity relative to the patient's normal epithelium is established in small PDO series and bulk correlation structure; Wnt/MYC to clock links are experimentally supported in mouse and cell lines, with mechanism disputes (REV-ERBa vs MIZ1). Not shown: whether human CRC cells keep a coherent clock out of phase with the patient, or what stromal cells do.

## Q6. Division history (epiTOC) and clock disruption

| First author | Year | Journal | DOI / URL | Design | Main claim | Relevance |
|---|---|---|---|---|---|---|
| (authors not seen; epiTOC) | 2016 | Genome Biol | https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-1064-3 | Human methylation, epiTOC | Mitotic-clock correlates with cancer risk | Method anchor |
| Teschendorff | 2020 | [UNSURE] | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7315560/ | Comparison of mitotic-like clocks, epiTOC2 | epiTOC2 best for preneoplastic lesions | Method |
| (authors not seen; stemTOC) | 2024 | Nat Commun | https://www.nature.com/articles/s41467-024-48649-8 | stemTOC | Improved mitotic counter | Method |
| (endometrial mitotic age) | 2025 | [UNSURE] | https://pmc.ncbi.nlm.nih.gov/articles/PMC13576881/ | TCGA endometrial | Mitotically young tumours enriched for proliferation; older for immune infiltration | No clock |

Verdict: No paper found that relates mitotic age or division history to clock coherence or disruption in tumours. The two literatures are separate; the link appears unaddressed.

## Explicit answers

(a) Stroma keeping the patient's time while cancer cells do not, in human tumours: NO paper found. Closest: Shilts 2018 (speculation that stromal/immune clocks may be normal, untested), Broadberry 2018 (tumour epithelium rhythms suppressed, stroma not measured), Damato 2025 (tumour clock follows the host in GBM models, the opposite direction, mouse/in vitro).

(b) Cancer cells carrying a coherent clock desynchronised from the patient: PARTIAL, only bulk and indirect. Vasilyev 2026 (preprint, TimeTeller, 1,286 breast cancers: functional-looking clocks, phase uncorrelated with sampling time in 108 samples) and COFE 2025 (tumour phase unrelated to matched healthy tissue phase, population-level) come closest. Neither separates cancer cells from stroma, uses per-patient host references, or is validated in cultures. Patient-derived cultures (Chun, Broadberry) show lost or weak rhythms, not coherent desynchrony.

(c) Tumour-wide (stroma included) loss of the glucocorticoid response: NO paper found. Closest: Shen 2020 (dexamethasone-responsive genes mostly down in bulk TCGA tumours, partly copy loss; bulk, no cell-type resolution, no clock link; NR3C1 result in an unread supplement).
