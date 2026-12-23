# Notes, Figure S1 (2026-12-23)

Not in the figure though in the storyline list: core-loop re-reads of 47 statistics (A336; no table found, only the RP entry), gate power and coverage
maps (A154 `n1_map.csv`, `lower_bound_coverage*.csv`; V154.1 and V154.3 fail as scored, only the null-rate panel G is drawn), pre-mRNA leads recovered
untimed (A342-A344; `leads.csv` not documented enough to draw safely), adipose over the day (A113; mixed), baboon truth (in main Figure 1), spike-ins
(archive), A162/A163 coverage (V162 fails: 19 and 16 of 32 cells pass). Data for these exist except A336.

## Choices and disagreements
- A: the registered FAIL is shown (r 0.679 against 0.7) next to the whole-day truth against the same out-of-window truth (0.821): the test is limited by the
  truth (133 donors on a 14 h arc). The storyline's "timed estimates from the window donors reach 0.491" was not found in these files.
- B: "PM minus AM angle 19.73 h against 18 h expected" is an angle in hours of the 24 h cycle; the CSV does not say how 18 h follows from the surgery hours, spell it out
  in Methods. The 7 variants are one analysis, not replicates.
- C: the 200 + 200 gene-set values were not stored by the scoring runs; recomputed with the A285 builders (`draw(None)`), clock values reproduce the scored ones. On
  the core loop MuTHER fat-skin (0.311) is inside the matched and narrow responsive sets (p_cal 0.057 / 0.197) and passes only the broad family (0.018). The
  figure draws the broad family because the narrow one is not calibrated (A285).
- E: Manella has 3 tissues (failed by design); Xin 4.
- F: the knockout does not fully remove the correlation: EC-Fibroblast stays at 0.75, above the matched q95 0.62 (H354.1 FAIL as scored: the registered rule needed
  all three inside). The "why gene sets" argument rests on 2 of 3 pairs.
- K: small numbers (30 runs per cell with a clock). The gate alone is not specific in these simulations (0.10-0.20 false passes), the matched set is what removes them.
- N: the storyline's "20/52 before, 1/52 after" is a real-data number from the RP (A509), not in a CSV I could find; the panel shows the simulation analogue
  (coupled data, amplitude 1, hospital hours: 0.405 -> 0.015 at n 20).
- CRITICAL, found while drawing: in the same simulation (`A509 single.csv`, scenario "correct", amplitude 1, hospital hours) the final "detached" call on COUPLED data is
  still wrong in 0.175 (n 20), 0.43 (n 40) and 0.535 (n 70) of runs (`detached_new`); amplitude 2 gives 0. The shape rule fixes shape flags, not detached calls at weak
  volume in hospital-hour designs. Not drawn (H509.1 only tests shape flags); belongs in the limits of the detached rule and could use a registered check against the real
  designs (volume, n).
- O: d* with a pooled host prior is biased by -0.09 to -0.14, with the arm prior about 0; contrasts must use the arm prior or a common spread d*.
- Reviewer (independent, 2026-12-23) asked for keys on greys and colours, one null encoding, panel B as a dot strip, counts in J, reference lines in G and K; applied.
- G (new, requested by the coordinator): 34 cells = A252 `score_datasets.csv` (14) + A256 `score_cells.csv` (20); 23 within 1 h, 30 within 2 h. The A256 outliers
  (implied 16-18 h against 14.3 h protocol) are the GSE59088 exercise arms named in RP.
- H: the breast value (Spearman 0.558, A200) is seen data (labelled so in RP) and per-patient values were not saved, so the gene sets are the stored median and q95 only;
  breast and hour of death use different statistics (Spearman vs circular R), so the shared axis is only "correlation with recorded hour". Timed adipose (A113) is not
  drawn: only p values against permuted subjects exist, no gene-set values, and the muscle pass is post hoc.
- I: the 200 + 200 pooled sets are those of GSE118280 alone (A252 H252.1), recomputed with the scoring code (rho 1.265 reproduces).
- Heart (B) and core-loop pairing (C, A348) are in the figure as asked.

## Second drawing (2026-12-23, main session)
- **Error corrected.** The first caption said that the two heart surgery groups "differ by 19.73 h against the 18 h the surgery hours predict". 19.73 h is the
  direction in which the state moves on the clock face, not a difference in hours. The panel (internal time per group on a 24 h axis) was misleading as well: two groups centred
  on their common mean always fall about 12 h apart, whatever the hours between them. It is now drawn as the move on the clock plane with the expected direction.
- Dropped: cell line control (one pair is in Figure 1G, the values are in the caption), hour of death against gene sets (Figure 1G), elapsed time as a one-row panel (caption).
- Weak points: J is below its registered bar; E falls to the matched genes in the largest cohort (680 twins); in F two of three knockout pairs lie at the 95th percentile, not
  clearly inside it (0.629 against 0.636; 0.661 against 0.666), and the third is above; H uses 30 cohorts per point with a clock.
