# Notes, Figure S5 (figS5.py writes figS5a and figS5b; data map for Figure 5 in notes/data_fig5.md)

Cut or changed against the storyline list:
- Not drawn (no output table or nothing new to draw): detection limits A349 (only the per-organ table is used, panel c); the ventilated shared state A109 as an excess table; "outputs gain shared rhythm" (A418); glucocorticoid prediction A551 and own noise without gene noise A412/A549 (numbers are in notes data_fig5.md, the A549 table was not located); intubation timing A457c; donor-management glucocorticoids A136; compass E6 reading (one number, D_rho 0.810, p 0.139); single-cell disease rows A165/A167/A230; CHIRAL age result A101b; A479 forest of every design (replaced by panel l, A558 body coupling, which covers more designs); uninvolved skin A115 and keratinocytes A160 (no CSV checked); lesion outputs A487; calibration rule A308; obesity RIN-rematched lean A450/A455 (no folder found; panel j shows A546); obesity skeletal muscle shown in j; COPD without steroid users and offsets against feeding reliance A543/A545 (A545 amplitude on timed hours not drawn; panel k only shows the living-lung non-replication).
- Panel a: the storyline promised "compression of pair phases towards 0/12 h". The aggregate histograms (65 pairs) do not show it: all three groups lie within +-4 h. Either use the per-pair scatter (main 5e) or drop the claim of compression from the text.
- Panel d: the tertile contrast has no interval and no matched null in the stored table (only the percentile 0.01 in descriptive.csv); ventilated vs fast has no interval either.
- Panel e mixes two sources (A554 alignment: 98 slow, 74 intensive care; A314: living brain, brain death). The storyline quotes 0.156 (106) and 0.142 (380) from A27; both exist and differ by donor set. Decide which to quote.
- Panel h: culture phases (degrees converted to hours at 15 deg/h), means over mice; no intervals exist for the shifts (the storyline says E, no interval).
- Panel i: only T2D, hypertension and smoking exist in the A306 output (the storyline says five powered readouts); smoking gain is not powered.
- Panel l: A558 body coupling only; designs without a stored `details/body.csv` coupling row are absent. Fatty liver d* -0.120 (-0.227, -0.012) excludes 0 but was not called (check the A558 call before the text says "nothing changes"). Atlas designs have wide intervals (MDE up to 0.5): "steady" is not shown there.
- Panel m: sign convention: clocksync offset < 0 is later. The own-profile core row reverses (+0.915 in clocksync sign, i.e. earlier), drawn as -0.9 h later; the text calls it fragile. A518 intervals are 1.645 times the swap-null SD, not bootstrap.
- Panel n: A254 offsets are in clocksync sign, negated. Uterine fibroid is left out (not scored on its own).

Weak points seen while drawing:
- Arrangement (A379) and volume (A382, A373) for chronic disease have not been rerun with own group baselines (A558 covers coupling, offsets only); mixing the two in Figure 5a should be flagged.
- Depression and COPD volume are "not decided" in A382 and their upper arrangement bounds (0.525 for COPD) approach 0.621.
- Brain-death arrangement: registered D_rho 0.621 (p 0.0045) against compass 0.810 (p 0.139): the figure should lead with the registered value and call the compass one descriptive.
- Panel g: removing one tissue changes D_rho by -0.12 to +0.10 (Whole Blood, Nerve lowest; oesophagus highest); never reaching the stress-responsive 95th percentile 0.152.

## Second drawing (2026-12-23, SUPPLEMENT_PLAN.md)
Changed: page a is now A order intervals (band = sudden-death pair spread), B loud organs lose most (log axes, fold; no table names), C alignment, D order kept (gene-set dots, one legend), E brain death keeps volume, F new (A564 brain_death.csv: all organs / without blood / without one organ, bars to the mean 95 % of the strength-kept null), G new simulation (A564 rates.csv; grey = labels exchanged = `reject_raw`, blue = strength kept = `reject_strength`; the third rule "corrected", the compass default, is not drawn), H mice as `slope` + `end_labels`. The old pair-phase histogram and old G (A317 leave-one-tissue-out) are gone. Page b: I-K in folds on log axes with the smallest change seen as bands, M swapped to all clock genes filled / core genes open, words per plan, state rows in the state colours.
Weak points:
- B, I, K: the tables hold log ratios of clock-plane variance (|z|^2-like), not of volume (its square root). Panels are labelled "clock variance ... [fold]" rather than "volume", because exp(log ratio) is a variance fold; a volume fold would be its square root. The plan says "volume [fold]": decide.
- F: A564 values (all organs 0.57-0.73, five seeds) differ from the old A317 D_rho 0.621 and leave-one-out 0.504-0.719; here 0.429-0.631 (strength-kept null). Same data, different permutation scheme and cohort cut; the registered test is A317. Without blood the loss is smaller (0.36-0.58) but still above its (smaller) null: blood carries part of the order but not all.
- G is a simulation of one design (244 reference, 79 and 301 donors, 12 compartments), not data; "half reordered" is still called 66 % by the strength null, so the test does not claim a reordering is rare. The old null already gives 8.5 % false calls at equal clocks.
- L caption of the old figure said fatty liver was the only interval excluding 0: inflamed gut (0.004 to 0.050) also excludes it; corrected.
- A: grey band meaning is only in the caption. H: the second phase is a culture phase, no intervals. I smoking volume is not powered (open).

## Error found while checking (main session, 2026-12-23)
- **S5a E, sign.** `A315 descriptive.csv` stores sudden deaths *over* intensive care (`fast_vs_postmortem`, Q* +0.404). Both drawings and both captions had it as intensive care over
  sudden death, i.e. louder clocks in intensive care, against Figure 5D. Now drawn as intensive care / sudden death = 0.67. The brain-death row was right.
- S5a C: "intensive care" (74 donors, A554) and "living brain" (79, A314) are the same state; one row is kept (A314, which stores the null).

## 2026-12-26
Row "new cohort" in M (A623, PSORT, 138 patients before treatment; bootstrap intervals). The row of GSE154200 (A183), before "new cohort, blind", is now "blind cohort", as in the text.
