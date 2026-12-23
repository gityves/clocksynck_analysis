# Notes, Figure S6 (2026-12-23)
`figS6.py`; every value from an output table (paths in the docstring). Panels: a pairing over gene sets, b heterogeneity forest, c core loop at the line,
d purity, e outcome, f clock-gene deficits and adjustments, g louder stroma / colder tumours, h glucocorticoid responsiveness bound.

## Not drawn (storyline S6 list), and why
- Immune compartments (A227, A271, A404), CoFE re-read (A265, A267), disruption scores (A207), PER1 in cancer cells vs adjacent epithelium (A431, A432): no ready compact table found in the time.
- Composition-rhythm bound (A402b `A401.../output/a402b/tests.csv`, A402c `r1.csv`) and stromal fraction vs gain (A440 `a440/decomposition.csv`, slope 0.018 vs 0.147): tables exist, loadable, not drawn.
- Outcome panel (e) shows only the pooled hazard ratio: per-cancer hazard ratios and the METABRIC single-cohort result (A191) were not found as tables.

## Numbers that disagree with or are absent from the storyline
- P5 (louder stroma, colder tumours): `A427_cancer_meta/output/per_readout.csv` still holds the pre-erratum pooled value (-0.112, p 0.054); the panel uses the A512 rerun (`A512_dedup_audit/output/p5_per_*.csv`: -0.0999, p 0.089), as the storyline. Regenerate or flag the A427 file.
- Pairs of the four blind additions (ESCA 13, LUSC 51, STAD 34, HNSC 43) are from the storyline text; `A401.../score/per_cancer.csv` has the pairing value only. Verify.
- Weak point, pairing against responsive genes: only LIHC and KIRC exceed their own responsive-set 95th percentile (BLCA 0.521 vs 0.560, LUAD 0.488 vs 0.507, PRAD 0.427 vs 0.513 do not). The pooled value does (0.365 vs 0.310). "Pairing holds in 7 of 10" is against the permutation null only. Per-cancer matched sets: only the median is stored.
- Heterogeneity: prediction interval -0.115 to 0.446 includes 0; a new cancer type could pair at the matched level.
- Core loop: matched q95 0.274 here (storyline 0.275, rounding); the verdict "at the line, not decided" stands.
- Purity: UCEC not in the pool; per-cancer D noisy (PRAD +0.33, KIRC +0.19, LIHC -0.19, THCA -0.15), pooled 0.025 with MDE 0.162, so large single-cancer effects are not excluded.
- PER3 is not carried into the purity / sampling-time adjustment (A430 registers PER1 and RORA only); its adjusted interval nearly touches 0.
- Outcome: HR 0.976 (0.920-1.036), tau 0 over 9 cancers: a bound, not an absence.
- Glucocorticoid bound: intervals are 1.96 x the permutation-null SD around the slope (the registered power MDE is the grey band).

## Review
An independent agent read the PNG. Applied: mirrored MDE bands (d, h), legend entries for pooled / prediction interval, "no interval" for the unadjusted point. Not applied (judgement or time):
merging c and e (single-row panels) into smaller cells, a direction cue on the g axis, dropping the permutation-null tick in a (kept: it is the registered null).

## Second drawing (2026-12-23, SUPPLEMENT_PLAN.md)
Changed: old B (forest) dropped (Figure 6B); order is now A pairing, B pooled all clock genes / core genes, C purity, D stroma, E deficits (folds, 2^log2, log axis, legend "corrected for"), F cortisol, G survival (short panel beside B). Panel A shows three marks per cancer: diamond, light bar to the median of matched genes, dark tick 95 % of stress genes; the permutation-null tick and the PER-free ring are gone (the PER-free values are still printed by the script). Words per plan ("agreement", "stress genes", "cortisol score", "healthy organs").
Weak points:
- The matched 95 % per cancer is not stored (only the median, `matched14_median`), so A draws the median as the bar while B draws 95 %: the same grey bar means two things (legend says which). A per-cancer matched 95 % would need a rerun.
- In A the diamond lies left of the dark tick in 8 of 10 cancers: the figure shows plainly that agreement beyond stress genes holds only in LIHC and KIRC; the message is the pooled one, not per cancer.
- E: matched-gene bars are 5 % values of log2 deficits turned into folds; PER1's bar is a sliver near 1, PER3 and RORA bars are wide.
- The cancer list in the caption includes OV, PAAD, CESC, ESCA from D.
- F row labels: "healthy organs" stands for GTEx (the caption names it).
