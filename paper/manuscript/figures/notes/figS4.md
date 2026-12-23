# Figure S4 notes (2026-12-23)
Script `figS4.py` (sources in its docstring). Aggregates of public data only. Panels a-l. An independent reviewer read the PNG; its fixes were applied (direct row labels, key for the adult-size markers inside g, annotated gate, band and dashed line, standard C labels).

**Changed against the storyline S4 list**
- Brain by window (f) is here, as asked, not in Figure 4. Kang windows from A239 `l1.csv`; Cardoso-Moreira forebrain / hindbrain from A237.
- "Leave-one-fetus-out of the four-organ gate (A505)": the stored table is the heart-kidney pair (`loo_heart_kidney.csv`), 6 shared fetuses; panel j draws it. The liver-lung pair does not pass (z -0.33, `gate.csv`) and is not drawn.
- Not drawn: A241 organs of one fetus (not powered), A181 design-limited gates, A264 hormone receptors (D), A238 gonad classes (endothelium C 0.523, Holm 0.056), A535 organised variance. Candidates for a second page.
- Null dots exist only for panel c (A307's 200 matched sets); other panels draw q95 ticks because only q95 is stored (full companion values of 14 main-figure tests: `data/fig4_null.csv`).
- Panel g takes heart / kidney expectations from A243 feasibility and forebrain / hindbrain / ovary from A240 `curve.csv` (arm cm): same construction (median C of adult subsamples).

**Numbers to watch against the storyline**
- Liver composition: primary adjustment 0.426 is still clock-specific (A438 `c.csv`); s1-s3 (0.439, 0.313, 0.365) are not. "Lost under broader models" holds only for those.
- `presentation/output/fetal_clock/lead_bounds.csv` T_min (adrenal 6.8 h) differs from the storyline's "at least about 10 h; 3.6 h under-reading": different calculation (A338/A339); not drawn.
- A240 `bound.csv` excludes only 0.35 of the adult clock for the 4-20 wpc heart and kidney readouts; the storyline and panel g use A243 (half and three quarters).
- Postnatal controls rest on 9 to 12 samples (heart 10, kidney 9, liver 12).

**Weak points seen while drawing**
- Core loop (d): only the blind adrenal is clock-specific; lung (0.473) and liver (0.686) are not (liver responsive q95 0.712). "The core loop keeps the pattern" holds for the adrenal only.
- Prenatal brain (f): matched q95 0.57 for the 20 Kang brains: the readout could not have excluded a clock of a size adults show. Drawn with the bound.
- Signal layer (c): adrenal cortex W passes, L does not; lung both; liver neither. Two statistics over three organs is a table more than a picture; it may belong in the text.
- Loudness (l): kidney at >= 12 weeks is loud (1.87) without clock shape, mixing two cohorts; Kang brain not drawn.
- Nothing fetal shows period or maternal dependence; lead (k) is conditional on a 1 h lifetime.

## Second drawing (2026-12-23)
Redrawn after `SUPPLEMENT_PLAN.md`; data loading and numbers unchanged (checked against the old caption: every C, LR', lead and z value agrees). Eleven panels became ten.
- A: composition removal is now one panel, adrenal purple and liver green, one grey area for 95 % of gene sets (higher of matched and stress at each correction); the liver LR' panel moved to the caption.
- B (new form): core genes alone and, under a line, the cortisol-score-removed readout (old C/E, slope with four marks). One panel instead of two small ones. Bars to the 95 % value, no ticks.
- C: signal layer reduced to W with matched dots (old panel carried W and L).
- D: fetal C against adult clocks as rows with a bar from half to full strength, dot at three quarters (the old legend of four markers is gone); "half" and "full" labelled directly.
- E slope + `end_labels`; F brain, Kang arrays only (forebrain and hindbrain by age are in E); G mouse embryo with bars; H lead as horizontal intervals; I volume as fold on a log2 axis; J gate leave-one-out with the lost fetus red.
- Words: no LR', W/L, PCs, core loop, loudness, responsive; amendments only in the docstring and caption.
- Fill is uniform: filled = beyond both gene-set families. D and E show it too (all fetal readouts in D are open).

## Weak points seen
- B: "core genes alone" is carried by one organ (the blind adrenal); the plan's wording "core genes alone" invites over-reading, the caption says so. I put the cortisol-removed rows (14 genes) on the same axis as the core rows (11 genes); the header text separates them but the 95 % bars differ.
- D: forebrain and hindbrain lie inside the range of an adult clock at half to full strength (their gene-set bound is wide), so the panel supports "heart and kidney were quieter than expected", not "all fetal organs". Testis is not drawn (no A240 curve).
- I: only the Cardoso-Moreira series; kidney has no value at 13 y and up (NaN in the table), the kidney line ends one window earlier. Filled/open (p < 0.05) is stated in the caption only. The volume fold uses the natural-log ratio exponentiated.
- J: six dots and a line; and a single post hoc fetus. Candidate to move to the caption.
- C: the matched dots exist only here; elsewhere the 95 % value is a bar, so a reader meets two encodings of the same idea.
- Not in paperfig: a "bar to the 95 % value" helper (the script has `hbar`), and a group header for rows (done with text).
