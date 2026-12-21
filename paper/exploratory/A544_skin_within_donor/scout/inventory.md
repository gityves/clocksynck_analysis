# A544 scout: skin, within-donor epidermis vs dermis, healthy vs psoriasis non-lesional (inventory only, 2026-12-21)

Read-only: GEO/Census metadata, local soft/series-matrix files and library names only; no expression statistic computed.
Donor counts from on-disk soft files (GSE173706, GSE228421, GSE278330, GSE162183, GSE206391, GSE202011, GSE314158, GSE26866) are verified; others are from web pages and marked.

## Result: no public dataset reaches >= ~15 donors per group (healthy AND psoriasis non-lesional) with keratinocytes and stromal cells in the same donor.
The largest group counts are 8 healthy / ~10 non-lesional (GSE173706), and ~18 non-lesional donors without any healthy group (GSE278330, immune-isolated).

| Rank | Accession | Technology | Donors healthy / PsO non-lesional / PsO lesional | KC + fibroblast/endothelial labels | Data public, size | Body site | On disk |
|---|---|---|---|---|---|---|---|
| 1 | GSE173706 (Ma et al. 2023 Nat Commun; HRA/GSA mirror not needed) | 10x scRNA-seq, whole skin (epidermis + dermis dissociated together) | 8 / ~10 (11 libraries, "peripheral normal" PN; 30696 has two visits) / ~13 (14 libraries; PN-PP pairs 10) [verified from soft] | Yes in paper (keratinocytes, fibroblasts incl. SFRP2+, endothelial); archive cell annotations already used in A160. Author annotation in GEO: not verified | Per-library count csv.gz in GEO RAW (~GB scale); ok | Not recorded in GEO (unverified in paper) | YES `psoriasis_sc/GSE173706`; also `pseudobulk*.h5ad` there |
| 2 | GSE278330 (Risankizumab, Nat Commun-type, Kim lab) | 10x scRNA-seq of immune-enriched/isolated skin cells; includes healthy libraries only via GSE183047 / GSE151177 (not in this series) | 0 in series (10 healthy libraries cited from earlier series) / 18 donors with pre-Tx NL / 21 donors pre-Tx LS (+ post-Tx) [verified from library names] | Keratinocytes reported in summary; fibroblasts/endothelium UNVERIFIED (immune-cell isolation protocol, likely depleted) | RAW.tar 710 MB, on disk | not recorded | YES `psoriasis_sc/GSE278330` |
| 3 | GSE228421 (Cole/Griffiths-type psoriasis resolution) | 10x scRNA-seq full-thickness biopsy | 0 / 5 / 5 (+ day 3 and day 14) [verified] | Expected (full thickness); author labels not verified | RAW.tar, on disk | not recorded | YES `psoriasis_sc/GSE228421` |
| 4 | GSE202011 (Castillo et al. 2023 Sci Immunol) | Visium spatial, layers annotated by histology (epidermis, dermis) | 3 / 5 PsO + 4 PsA = 9 / 6 PsO + 5 PsA = 11 [verified from series matrix; paper says 3 healthy donors, 5 biopsies, 9 NL, 11 L] | Spot-level layer clusters (epidermis, dermis) rather than cell types; spots mix cells | Visium counts in GEO RAW, 44 MB tar on disk | not recorded | YES `skin_layers/GSE202011` |
| 5 | GSE206391 (Schabitz et al. 2022 spatial, NC inflammatory skin diseases) | Visium | 0 healthy / 5 PsO NL / 7 PsO L (+AD, LP) [verified] | Spots only | 1.7 GB h5, on disk | not recorded | YES `skin_layers/GSE206391` |
| - | GSE162183 (Cheng-type full-thickness psoriasis) | 10x scRNA-seq | 3 / 0 / 3 lesional (collection: lesional regions only) [verified] | Yes, in Census collection b1fd6a09 (labels present on CELLxGENE; the only Census psoriasis dataset) | counts tab.gz on disk | not recorded | YES `healthy_skin/GSE162183` |
| - | GSE314158 | CosMx 6k FFPE spatial | 2 reference / 7 NL / 7 LS patients [verified] | Per-cell, metadata file present (10 MB); cell-type labels not verified | 58 MB expr + 11 MB metadata, on disk | not recorded | YES `skin_layers/GSE314158` |
| - | GSE26866 (Mitsui LCM microarray) | LCM EPI / PD / RD / ICs + whole, Affymetrix | 0 healthy / 7 patients with NL and LS (EPI only n=6 samples, PD 3, RD 3) [verified] | Compartment, not cell type; no healthy | on disk | not recorded | YES `skin_layers/GSE26866` |
| - | GSE68924 and sets 68923/68937/68939 (LCM dermis/epidermis arrays) | LCM Agilent | set 1 dermis: 2 healthy / 0 NL / 3 L [web, unverified for other sets] | compartment | small | not recorded | no |
| - | GSE151177, GSE183047, GSE220116 (Michigan/Kim emigrating-cell or immune-enriched scRNA) | 10x, emigrating or immune-enriched cells (46% leukocytes, ~50% keratinocytes) | 5-10 healthy / 1 NL / 11-13 L [web] | keratinocytes yes, fibroblasts/endothelium essentially absent | small | not recorded | not on disk (GSE151177, 183047, 220116) |
| - | Census (cellxgene API, collections listing, disease contains psoriasis) | - | Only one dataset: GSE162183 (above). No Census dataset labels psoriasis non-lesional. Healthy skin comparators in Census (Reynolds 5 donors, Ganier 20 donors, palm/sole/hip, split epidermal differentiation) are different studies and would confound batch with disease | - | - | - | healthy ones on disk under `healthy_skin/census_*` |
| - | Reynolds 2021 E-MTAB-8142 | 10x scRNA-seq healthy (and AD) skin, many donors, enzymatic split | healthy 5 donors (Census extract) / no psoriasis | yes | on disk | recorded | YES |
| - | GSE154200 | bulk RNA-seq whole skin (not epidermis/dermis separated) | 87 psoriasis persons paired NL+LS, no healthy | no | on disk | not recorded | YES (A183) |

Not found (searched, nothing public): single-nucleus psoriasis skin atlas; Census collection with psoriasis non-lesional; bulk epidermis+dermis separation in both healthy and NL psoriasis with >5 donors. Checked via search only, not verified: Billi/Gudjonsson 2022 psoriasis single-cell; the "2023 integrated atlas" (106,675 healthy + 79,887 psoriatic cells) in PMC10562854/PMC12439697 may have a public integrated object (unverified).

## Ranked short list
1. GSE173706: 8 healthy vs ~10 NL donors (best, whole skin, keratinocytes and fibroblasts present); already on disk. Power limit: A160 found MDE > 1.7 h for keratinocyte-based readout at this size; stromal pseudobulks per donor need checking (>=50-100 fibroblast/endothelial cells).
2. GSE278330: 18 NL donors, no matched healthy in series (healthy only from separate immune-enriched series GSE183047/GSE151177); stromal content likely poor (unverified).
3. GSE202011 (Visium): 3 healthy vs 9 NL vs 11 L; epidermis/dermis spot layers annotated, but donors few and spots mix cells.
4. GSE228421: 5 NL donors, full thickness; healthy group absent.
5. GSE206391 / GSE314158: NL and LS only (5-7 donors), healthy absent or 2.

Conclusion: >= ~15 donors per group is not reachable with public data. Feasible designs are (a) GSE173706 (8 v 10), possibly pooled with Census healthy skin of other studies at the cost of batch confounding, or (b) NL-vs-lesional within psoriatic donors (GSE278330, 18-21 donors; GSE173706, ~10; GSE154200 bulk, 87 persons), which tests lesion, not the non-lesional vs healthy contrast.
