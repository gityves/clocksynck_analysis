# Notes, Figure S2 (2026-12-23)
Panels drawn: a-k (see `figS2.py` docstring for sources). Every printed value was checked against the stored tests (rho 0.653 / 0.375, T 0.386 and its matched 95th percentile 0.276, leverage 0.165, 19 of 19, 0.794 / 0.808).
## Cut or changed against the storyline
- Not drawn: macrophages (A288) and cortex classes (A274, A280; null-draw files exist but the statistic is a pooled D / T without per-set q95 in the table), the adrenal's place (A296, A299; labelled optional), the sheep glucocorticoid link (A386), the A312 elasticity and A336c / A360 H360.2 controls (only A375 drawn), living-tissue gain ratios beyond the three pairs. Reason: S2 already has 11 panels.
- Blood (a): the storyline also names living blood (A520: retained share 0.30; PER1-3 retain 0.83-0.90). Not drawn here; the data exist (`A520_blood_composition/output/{summary,clock_genes}.csv`) and fit a small extra panel (retained share per clock gene against the median).
- Cross-species (d-f): storyline gives T 0.386 and "carried by baboon-sheep"; the figure shows human-sheep at 0.13 (13 organs), the weakest pair, and in panel f it lies inside the cloud of the 200 matched sets; only baboon-sheep stands out clearly. The mean T (0.386) is above the 95th percentile of the 200 sets (0.276), as stored.
## Numbers that differ slightly from stored tables
- b: percentile of the clock among matched sets from my recount of all 200 sets (human 66, baboon 51, sheep 30) differs from the stored 75 / 59 / 32 (valid sets only); the caption quotes the stored ones.
## Weak points noticed
- Brain (b): in sheep the clock is at the 30th percentile of the gene sets; for the baboon at the 59th. "Not specific" is easy to read, but "clock genes are also not lower" would be equally right; the claim that the brain's low coupling is a general feature needs the sets to be the same type of tissue-wise genes.
- Living gain ratios (c): the pooled interval contains zero and the GTEx ratio; one of the three cohorts (omental/subcut. fat) and the cardia/oesophagus pair are undecidable, so the figure says "no support", not "refuted".
- Composition phase (h): the panel shows no bound line; the within-0.13 h statement (A295 `phase_within_bound`) has no stored bound value in `tests.csv`, only `phase_tau_h`.
- Panel k: both dotted thresholds are the same quantity as the A366/A368 `threshold` column; explained only in the caption.

## Second drawing (2026-12-23, SUPPLEMENT_PLAN.md)
- Form: one legend row on top (clock genes, matched / stress genes, 95 %, open = core genes, organ systems) replaces eight panel legends; every axis in plain words; gain exponentiated to folds on log axes (B, C, D, E, G); percentages in J; bars instead of the old 95th-percentile ticks in A (light bar to 95 % of matched genes, dark band for the stress genes); C and K name rows in words, "living" / "post-mortem" labelled on the panel.
- Same numbers as before (all printed lines agree with the old caption: rho 0.653 / 0.375, T 0.386 vs 0.276, leverage 0.165, 19 of 19, 0.794 / 0.808). Only changes of presentation: C is now a fold (exp of the log ratio).
- No panel dropped. K: the dotted lines are the stored `threshold` (95 % of the timing-only simulation: 0.209, 0.253), not "if as in GTEx" as SUPPLEMENT_PLAN asks: no GTEx-size value is stored in the tables read (only `pct_alt_gtex`), so the label says "95 % of what timing alone gives". The old caption's "GTEx-size volume would reach 0.209 / 0.253" was a misreading of that column and is corrected here.
## Weak points (second drawing)
- H: two rows of dots, no bound line (no stored bound); it is the weakest panel and could go to the caption. A: stress-gene band is 5 to 95 % while the label for blood is "just above" it (52 against 47): the message "below matched genes" holds, "at stress level" does not.
- C: the first two pairs are open (too few people) but their intervals exclude the GTEx value for cardia / oesophagus only in the sense that the GTEx ratio is below the interval; wording kept to "not shown in the living".
- B: x axis spans three decades because some gene sets reach 0.002-fold; the clock is mid-cloud, so the panel says "shared", but the sheep clock sits at the 32nd percentile.
- Row names in K ("shared volume at the same phase") paraphrase the radial statistic Q of A368; a reader will need the caption.
