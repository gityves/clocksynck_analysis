# Weak points found while drawing the figures and writing the draft (2026-12-23)

Ordered by how much of the paper depends on them. Numbers from the output tables named in `../figures/notes/data_figN.md`;
per-figure details in `../figures/notes/figN.md`. Nothing here has changed the storyline: decisions are yours.

## 1. "A clock detached from the patient's" in oesophageal cancer cells (Figure 7, summary, title of §7)
- BMAL1 is not shown to run opposite to the morning genes there: r +0.06 (90 % -0.11 to 0.23), against -0.42 in the
  fibroblasts of the same tumours (A567, registered; reading "not decided", lower bound -0.108 against -0.10).
- The pattern test accepts a programme that moves only the morning genes (PER, DBP, TEF, CIART, NR1D1) with no clock: 94-100 %
  of simulated data sets at the clock's size, 40-60 % at half (post hoc). The gene-set families do not catch it.
- "Detached" is called when the upper bound of coupling is below 0.30. A simulated target truly coupled at about 0.14 is called
  detached in 78-100 % of data sets in hospital hours at n 70 (A509, `partial`), so the word covers "barely coupled". A quiet
  target beside loud stroma, the oesophageal case, was never simulated.
- **Corrected test (A569):** with the offset measured on other genes and all 14 genes used, the reference clock is rejected in these cells (p 0.002) and separate arms fit better; it is kept in their
  fibroblasts, lung adenocarcinoma, stomach and the fetal adrenal, lung and liver. "A clock" is not supported in oesophageal cancer cells.
- The shared-time gate accepts one arm of the clock too (0.99-1.00 of simulated data sets at the clock's strength; A569 Part B). Not corrected yet.
- **Update (A572, A577; user):** these cells read "not a clock": one clock is rejected (tolerant p 0.005), and separate programmes are rejected too (p 0.025, 0.005), so their two gene groups are
  linked, but not as the reference predicts. Wording: "clock genes that no longer follow the patient", no phase read.
- **What the data do support:** the clock genes of these cells vary together between patients, and hardly with the patient's time.
- **Suggested:** (a) the same test in further oesophageal cohorts (the interval misses "one-sided" by 0.008); (b) BMAL1 opposition as a
  condition of "clock-shaped" in the compass, calibrated first; (c) simulate quiet targets beside loud anchors.

## 2. The clock that runs in cancer cells (PI question 4)
- The pattern shared by 1,170 cancer lines has BMAL1 running with the morning genes (+0.12, 0.09 to 0.15), and so do fibroblast lines.
  Lines do not support a running clock, nor argue against one: cultures synchronised by handling and harvested near BMAL1's flat crest would look like the fibroblast lines (A567 post hoc; BMAL1 is not flat in the cancer lines). The pre-mRNA lead of the lines (0.61 h) lies
  inside the range of matched gene sets (S7I).
- **Lead worth a registered test:** the two cancers whose cancer cells do show the opposition (lung adenocarcinoma, pancreas) are the two
  whose cancer cells share the patient's time. If it holds in new cohorts, "cancer cells that keep the clock's structure keep the
  patient's time" is a stronger claim than detachment.

## 3. The loss of coupling is not shown to be the clock's
- Ten of ten cancers lose coupling, but planes of the same 14 genes without their circadian geometry lose as much (percentile 0.085).
- Classes contradict the eye: pancreas is "coupled" at 0.17, lung adenocarcinoma "unresolved" at 0.48, because the class needs shared time beyond
  gene sets. A reader will ask. Either explain in the main text or show the continuous values only.

## 4. Fetal clocks (Figure 4)
- BMAL1 opposition: blind adrenals -0.39, independent laboratory -0.28, cortex -0.16, lung -0.21; but +0.09 in the 46 pooled earlier adrenals.
- Shape of the states: excludes one slow factor, not "clock genes without a clock" (the intervals overlap that range; the slide version did show it).
- The liver passes one statistic and fails two. "Adrenal and lung" is the safe claim.
- Early (25) and late (19) subsets do not add up to the pooled 46.

## 5. "They differ in drive, not in noise" (Figure 3)
- The slope of own noise is 0.22 (-0.01 to 0.42) on 14 genes and 0.46 (0.15 to 0.68) on the core loop: the second is what damping predicts.
- Two panels pull apart: opposed feeding and light add up in G; removing the feeding rhythm leaves 0.72 in H where addition predicts 0.15-0.29.
- "Beyond gene sets in four species": baboon 0.503 against 0.502.
- **Suggested:** one model fitted to G, H and the baboon slope together, with its prediction for the human shift experiment.

## 6. The negatives of chronic disease (Figure 5)
- Organ order (A379) and volume (A382, A373) were not rerun with own group baselines; coupling and phase were. One consistent rerun is needed
  before submission. Ageing has no order row.
- Order is bounded against the brain-death value (0.62): COPD's upper bound is 0.53. The claim is "less than brain death", not "none".
- Atopic dermatitis (+0.26 h) and inflamed gut (+0.32 h) have 90 % intervals that exclude 0: write "within an hour", not "kept time".

## 6b. Brain death: the test was weak, the result is not
- The registered p (0.0045, A317) permutes labels. In simulation that rejects in 58-95 % of cohorts when one group's clocks are only quieter (A564).
- With a null that keeps the strength of the clocks: p 0.001-0.002, 0.0005 without blood, at most 0.011 without any one tissue, z 3.9 against gene-set
  95th percentiles of 1.1 and 1.3. Post hoc: the paper should name both.
- The whole compass run now says it: "reordered against fast" (p 0.002, 0.008 after correction). The storyline says so too since 2026-12-23.
- The between-arm order test of the compass also permutes labels and has not been simulated with arms of unequal strength.

## 6c. A person's clock volume (Figure 2F-G) is shown in sudden deaths and in sheep, not in living people
- Healthy sheep killed quickly have it on 14 genes (0.558, beyond both gene-set families; A385b), smaller than GTEx at the same design (0.64-0.72). So it does not need an
  illness or a human death. The core loop is undecided there (0.316, little power), and the run was scored as a deviation from its power gate.
- In 680 living women the volume that fat and skin share is not beyond matched genes at the same phase, and what they share at any phase is no more than the shared hour of the
  biopsy gives (A366, A368, both registered tests fail). A volume as large as in the deaths is excluded, one under half that size is not. The draft and the storyline
  now say so. Living pairs with a known hour would be needed to go further.

## 6d. Brain disease (Discussion)
- Rerun with compass (A565): no contrast holds. The one lead, less coupling in bipolar disorder (HBCC, p 0.003), was the bank's own controls: against a second bank's
  controls the patients do not differ (+0.02, -0.20 to 0.24, same ages). **A contrast with one control group cannot tell cases from controls**: worth checking wherever the
  paper has a second control group and has not used it.
- Alzheimer's: no loss of coupling (+0.08, -0.03 to 0.19) and no noisier clocks (0.90, 0.72 to 1.13) in the largest collection. This is the usable sentence.
- Four cohorts with several brain regions per person had been set aside in November (A253). Rerun (A568, Figure S8): regions keep step in psychosis (-0.05, -0.19 to 0.09) and in
  depression (+0.10, 0.01 to 0.19: any loss excluded). In psychosis the brain's time follows the hour of death less (agreement 0.21 against 0.55 in controls, p 0.02, beyond gene sets). It
  would be the paper's own point in a human disease, out of step with the day but not within, and it is one exploratory test of 36 against 36 on a nearly binary clock state.
- **Suggested, one registered test:** CommonMind prefrontal cortex with hours of death (46 schizophrenia, 46 controls; Seney 2019), access on request. If the donors' other region is
  released too, both halves of the claim can be tested in the same people.

## 7. Psoriasis (Figure 5F-G): the delay stands on one condition, the lesion's clock shape (A571, last word of 2026-12-23)
**A571 supersedes the A570 reading below.** Lesions and uninvolved skin pass the clock filter. Clocks of altered shape planted without delay in the same biopsies pass it and read 1.5 h late on 14 genes in at most 2.5 %; NR1D1 alone late, or the lesion shape of A521, never. On the core loop alone (registered test failed) up to 18 % do, but only when amplitudes depart by a log SD of 0.5 or more; the most distant of 28 GTEx tissues is at 0.43. To write: late, provided the lesion's clock shape is within the range of normal tissues. Open: the exact size, NR1D1's share, output genes that shift by only 0.4 h, the free-amplitude fits of A570.

**New cohort (A623, 2026-12-26; in the text, Methods, 5G and S5M).** PSORT, 138 patients before treatment: 1.4 h late on 14 genes, 1.0 h without NR1D1, 1.1 h on the core genes; both skins carry a clock. The condition above stays: no normal shape reads as late, amplitudes far beyond any normal organ's still do in up to 5.8 % (27 % on the core genes). NR1D1 again adds to the size (0.35 h, 0.21 to 0.50). Settled (user, 2026-12-26): without NR1D1 the discovery series read 0.9 h (0.7 to 1.2), weighted by precision like the other delays of the paragraph; the 1.0 h (0.8 to 1.3) used before was weighted by patients.

### Earlier reading (A570)
- In simulation the lesion's gene amplitudes alone make our estimator read 0.6 h late. With amplitudes free, nothing is left without NR1D1 (0.12 h, -0.22 to 0.55), and atopic skin reads the same as psoriasis. With peak times free as
  well: 0.18 h (-0.43 to 1.62), imprecise. **Main text, Summary and Methods reworded on 2026-12-23 (decision of the user: one message. The lesions run late, 1.5 h, 1.0 h without NR1D1; shape, free amplitudes and output genes in the Methods).** The points below were written before this test.
- 14 of 15 series are late. The exception is the largest held-out one (GSE13355, -0.29 h late, 90 % -1.16 to 0.54, 58 patients); the other 14 agree (heterogeneity p 0.56). Its pairing, single patients and single genes do not
  explain it. It has the weakest link between a patient's two biopsies, and its public values were adjusted for batch and sex; but GSE136757 was batch-adjusted too and is 1.6 h late, so the cause is open. **Test:** redo it from the raw CEL files without that adjustment.
- Held-out pooled q 0.051 on 14 genes, 0.005 on the core loop (the delay itself: p 0.004 and 0.002).
- The core-loop delay is smaller (1.0 against 1.5 h) and this is not only precision: the paired difference excludes 0 in the discovery series (0.55 h, 0.30 to 0.78), and NR1D1 alone makes it. Not decided in the held-out series.
- With each tissue on its own measured amplitudes, 1.2 h remain on 14 genes and 0.1-0.5 h on the core loop (A521). The reversal reported there mixes two profiles and moves atopic lesions as much.
- The main text says all this since 2026-12-23 (later the same day).

## 8. Method (Figure 1)
- DONE (2026-12-23): Figure 1D uses the current compass (`figures/fig1_organ_map.py`; r 0.936, amplitude r 0.957; the 0.925 and 0.869 noted here were of an older version). The registered test was scored with the first pipeline (0.945).
- Out-of-window truth (registered, failed: 0.679 against 0.70): taken out of the paper by the user on 2026-12-23, because a phase fitted on deaths of half the clock is a poor reference (whole-day donors reach only 0.703). It stays in `results_preliminary.md` (A123c). The 111 donors of Figure 1D are part of the recorded whole-day map (legend); the check on other persons is S1J.
- Phase differences between groups are calibrated on recorded times (A576): Methods, S1J, table of limits per chronic condition. Not covered: tissue with a changed clock shape, two tissues of one person.
- Person volume passes the stress genes narrowly (0.714 against 0.692; 0.726 against 0.714 in 34 violent deaths).

## Bookkeeping
- `A427_cancer_meta/output/per_readout.csv` still holds the value before the erratum (-0.112; A512 gives -0.100): regenerate.
- Colon injury: the table gives -8.92 h untimed (storyline -8.95) and -9.03 h timed (`WP0_integrity/output/a21_shift_without_lymphatic.csv`).
- Data hidden by axis limits in the first drawing: S2 E (testis), S3 B (the two quietest organs, one of them the only organ whose clock is not above matched genes),
  5 E (five stress-gene sets). `pf.clipped(fig)` now lists such points; worth running on the slides.
- S5a E had the wrong sign in two drawings (intensive care over sudden death is 0.67, not 1.5); A315's table stores sudden over intensive care.
- Not found in a table: the liver knockout interval -0.484 to -0.152; the pairs of the four cancers added blind (13, 51, 34, 43).
