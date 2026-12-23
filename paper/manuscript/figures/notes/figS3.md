# Notes, Figure S3 (2026-12-23)
Panels drawn: a-i. All numbers read from output tables by the script (printed lines at run time).
## Cut or changed against the storyline
- Not drawn: A310 population-of-oscillators model (verdict INADEQUATE, blocks A-C fail; table `A310_clock_model/output/verdict.csv`), A408 own term against cell sampling (excess 0.0004, upper 0.0067; s^2 1.30 vs q95 2.05; the stored `tests.csv` has no per-set values, only summaries), A417 Bmal1-knockout own noise (descriptive), A463 stage 1, aortic cell classes shifting together (A201 D 0.022 h, SMC minus fibroblast, `A201_aorta_jetlag/output/tests.csv`), the ICU rate per day (A547, S5).
- g: the time constants are not in an output table. Numbers come from the post hoc table in `results_preliminary.md` (2026-11-28, "logged values only"); the script recomputes them from the scored shifts and the two design constants (6 h / 5 d, 12 h / 3.5 d), which are typed in the script. Muscle core loop interval 5.4-14.0 d against the doc's 5.5-14.5 (rounding of the shift interval).
- d: the four alternative mouse waveform sets (A425) are labelled "waveform 1-4" in the figure; the identity of each (E, E2, H, Mf) is in `A395_baboon_timed_gain/output/a425/tests.csv`.
## Weak points noticed
- d: the registered mouse test (H397.1) failed because the mouse slope is not below 1 AND not separated from 0.5; the figure shows a mouse slope of 0.50 (0.29-1.05) and baboon 0.22 (-0.01-0.42): the intervals overlap, so the "law" is simply not established in the mouse. The stronger statement "own noise rises with gain in mouse" is excluded by none of the intervals except b_t = 0 (excludes 0).
- e: in intensive care the core-loop slope 0.24 excludes 0 while the 14-gene slope does not; the two readouts disagree (gene-level noise, A549), and the first mouse dataset gives -0.13 against 0.77 in the second.
- b: only 19 of 27 tissues beat the responsive 95th percentile: the shared-variance claim is solid against matched genes, weaker against stress-responsive genes.
- c: the clock is above the matched median in 27 of 27 tissues but above their 95th percentile in 10 of 27 (A294b "above in 27 / 27" in the storyline is the median comparison).
- i: sign of the drawn needle follows the figures' convention (negated shift); the aligned programme is the grey needle at 0 h.
