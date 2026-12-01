# Proposed ledger and abstract changes after the lung de-duplication erratum (2026-12-01)

Proposal only: `PAPER_BUILD_2026-11-30.md` and `ABSTRACT_DRAFT_2026-11-22.md` are not edited. Source of every new value:
`exploratory/A401_cancer_timekeeping/output/dedup_erratum/headline.csv` (old and new side by side) and `compare.csv`
(every value of every rerun table); RP entry "Erratum (2026-12-01) to A401-A453". No registered verdict changes, so no
class changes (5.3 R, 5.3b C / D, T28 E, T29 R, T30 D, T31 R, T47 C / D, T48 D, T50 D, T51 D / E, T18 as before).

## Ledger (PAPER_BUILD_2026-11-30.md)

| row (line) | old | new |
|---|---|---|
| 5.0 (43) | "beside A447 (tumours, 16 cancers)" | 15 cancers |
| 5.0 | M -0.346 (-0.391 to -0.202) at the companions' median (-0.356, q05 -0.594); parenchyma -0.423 | M -0.337 (-0.409 to -0.218); companions median -0.353, q05 -0.595; parenchyma -0.398 |
| 5.0 | LUAD +0.12 (0.38 -> 0.50) | unchanged (+0.120) |
| 5.0 | tumour SV 0.57 / 0.60 / 0.62; parenchyma 0.54 vs cancer cells 0.16; T/NK 0.13 | 0.60 / 0.60 / 0.62; cancer cells 0.17; T/NK 0.16 (myeloid 0.33, B/plasma 0.02 unchanged) |
| 5.3 (46) | C 0.432 (matched q95 0.029) vs fibroblasts 0.806 | C 0.424 (matched q95 0.015) vs fibroblasts 0.807 |
| 5.3 | 8 of 16 | 7 of 15 (LUSC, 7 patients after de-duplication, leaves) |
| 5.3 | A423 c_HIGH 0.560 (z 2.33, 25 patients) | 0.555 (z 2.25, 25 patients) |
| 5.3 | A440 z2 0.757 vs matched 0.288 | 0.724 vs matched 0.391 |
| 5.3 | A447 C 0.730 / c 0.290 | C 0.732 / c 0.282 (68 patients) |
| 5.3 | Holm over 14 cancers in A427 P3 (0.14) | 0.17 |
| 5.3b (47) | fibroblasts 0.806 (13 / 13), endothelium 0.696 (13 / 14), mural 0.685 (12 / 13), myeloid 0.277 (6 / 16), cancer cells 0.432 (8 / 16), T/NK 0.071 (0 / 14; inside responsive q95 0.081), B/plasma 0.029 | fibroblasts 0.807 (12 / 12), endothelium 0.695 (13 / 14), mural 0.685 (12 / 13), myeloid 0.265 (5 / 15), cancer cells 0.424 (7 / 15), T/NK 0.072 (0 / 14; inside matched q95 0.083 and responsive 0.093), B/plasma 0.006 |
| 5.3b | core endothelium 0.771, mural 0.812; median c cancer cells 0.162 | 0.774, 0.811; 0.171 (endothelium 0.604, mural 0.624 unchanged) |
| gap 12 (143) | "5 Kim and 9 Wu ... (82 LUAD, 35 lung_mixed)" | close: 21 patients (5 Kim, 9 Wu, 7 MSK HTAN = RU); LUAD 68, LUSC 7, lung_mixed 35; rerun done, no verdict changes; open remainder: A403-A426 not rerun (see below) |
| T18 (945), 1036 | pooled z 3.00 (2.16-3.84), prediction interval 0.56-5.45, 10 of 14 | 2.93 (2.02-3.85), prediction interval 0.26-5.60, 9 of 13 (LUSC leaves P2); core 1.42 (0.76-2.08), 2 of 13 |
| T28 (960) | H423.2 0.432 vs 0.172, Holm 0.030; Stouffer 2.57 | 0.430 vs 0.180, Holm 0.020; Stouffer 2.52 |
| T28 | A423 c_HIGH 0.560 (z 2.33); A427 P3 LUAD z 2.327, Holm 0.14; core z 1.61 | 0.555 (z 2.25); z 2.250, Holm 0.17; core z 1.66 |
| T28 | A440 z2 0.757 vs 0.288; A441 LUAD C 0.730 | 0.724 vs 0.391; 0.732 |
| T28 | "(THCA 0.39, KIRC 0.33, LUAD 0.29)" | keep as written (values seen when the subgroup was chosen); rerun LUAD 0.28 |
| T29 (961) | C 0.432 (631 patients, 16 cancers), q95 0.029 / 0.031; fibroblasts 0.806 (488, 13), q95 0.071 / 0.097; core 0.583 / 0.857; ambient 0.417; 8 of 16 pass | 0.424 (603, 15), q95 0.015 / 0.051; 0.807 (462, 12), q95 0.064 / 0.111; core 0.574 / 0.861; ambient 0.409; 7 of 15 |
| T30 (962), 1038 | uniform q95 0.515 vs one-axis q05 0.418; iota 0.552 (16 cancers); one-axis band 0.418-0.630 | 0.511 vs 0.405; iota 0.542 (15); band 0.405-0.622 (reading unchanged: between, not decidable) |
| T31 (963), 1038 | cancer cells 0.432 -> 0.329 (retained 0.762); fibroblasts 0.775 -> 0.414 (0.534), 382 patients; "0.76 vs 0.53" | 0.424 -> 0.330 (0.778); 0.782 -> 0.413 (0.528), 363 patients; "0.78 vs 0.53" |
| T35 (967) | A448 rho 0.307 (-0.233 to 0.679), companion q95 0.561 (73rd pct); fibroblasts -0.049 | 0.323 (-0.203 to 0.705), 14 types, q95 0.587 (73.5th pct); fibroblasts -0.036 (H401.1-2 unchanged) |
| 1038 | H441.1 C 0.432, 631 patients; H423.2 0.432 vs 0.172, Holm 0.030 | 0.424, 603; 0.430 vs 0.180, Holm 0.020 |
| 1040 | A423 0.560 (z 2.33), A440 0.757 vs 0.288, A441 C 0.730, Holm 0.14 | 0.555 (z 2.25), 0.724 vs 0.391, 0.732, Holm 0.17 |
| T47 (1052) | as 5.3b | as 5.3b |
| T48 (1053) | mean 0.361; Q 20.7 (df 12, p 0.054), I^2 0.42; q95 165.6 | 0.374; Q 19.6 (df 11, p 0.051), I^2 0.44; q95 145.8 |
| T49 (1054) | H447.3 | unchanged |
| T50 (1055) | tumour fibroblasts 0.571, cancer cells 0.162, T/NK 0.133; cancer-cell psi 1.65 vs 0.67-0.83 | 0.596, 0.171, 0.165; psi 1.62 vs 0.67-0.89 |
| T51 (1056) | LUAD C 0.730, c 0.290 | 0.732, 0.282 (cancer-cell C and coupling ranges unchanged) |

Proposed wording for the LUAD sentence (5.3, T28, T51): "Lung adenocarcinoma is the exception (25 patients in the
split test; descriptive): its cancer cells couple to the tumour's time (A423 c 0.55, z 2.25; A447 C 0.73, c 0.28, 68
patients)." The A440 sentence should drop "z2 0.757 vs matched 0.288" for "z2 0.72 vs matched 0.39": the gap to matched
sets narrows (1.85-fold instead of 2.6-fold).

New open item for the ledger (A7): A403-A426 were not rerun. A403's LUAD unit holds 14 copies; the A426 "blind
replication" took 5 eligible LuCA Wu LUSC units whose GEO originals were in A403's lung_mixed unit, so A426 was not fully
independent of A403; A427 P5 reads A403c. Check before citing any A403 / A426 / A427-P5 number.

## Abstract proposal (ABSTRACT_DRAFT_2026-11-22.md, Tumours bullet, lines 186-196)

| old | new |
|---|---|
| A427 P2, pooled z 3.00, 2.16-3.84; individually 10 of 14 cancers on 14 genes, 2 of 14 on the core loop | pooled z 2.93, 2.02-3.85; individually 9 of 13 on 14 genes, 2 of 13 on the core loop |
| A441 H441.1, C 0.432 against 0.806 in fibroblasts | C 0.424 against 0.807 |
| A427 P3, 0.34, I^2 0 | unchanged |
| stromal-vascular 0.69 vs 0.57-0.62 | 0.69 vs 0.60-0.62 |
| lymphocytes 0.10 vs 0.02-0.13 | 0.10 vs 0.02-0.16 |
| parenchyma 0.54 vs cancer cells 0.16 | 0.54 vs 0.17 |
| 43 patients 0.754 -> 0.311, 0.840 -> 0.757 | unchanged |
| beyond companions in 8 of 16 cancers (C 0.02-0.81), coupling 0.00-0.39 | 7 of 15 (C 0.02-0.81), coupling 0.00-0.39 |
| A423 c 0.56, A447 C 0.73 | A423 c 0.55 (0.555), A447 C 0.73 |
