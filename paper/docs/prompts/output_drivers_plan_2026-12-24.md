# Plan: what do output genes obey, their organ's clock, the body's time, or the cues? (draft, 2026-12-24)

**Status:** steps 0 to 4 are done as far as the data allow (A605 to A609 and A598 post hoc, 2026-12-24; see 8b and 8c); step 5 is parked. Each step becomes its own amendment (next free number: A605),
committed before its data are scored. Metadata, existing result tables and code were read to write it; no expression value was.

## 1. Question and what is known

outputs = a x own organ's clock + b x body time + c x cues

In health the three agree, so the strength of the clock-output link cannot tell them apart. Only cases that separate them count.

| if outputs obey | clock moved or weakened, cues intact | cues moved, clock intact | organ out of step with the body |
|---|---|---|---|
| own clock (a) | go along | stay | go with the organ |
| body time (b) | stay | stay | stay with the body |
| cues (c) | stay | go along | with the organ if the cue is local, else with the body |

| known | source |
|---|---|
| Mice: a lone clock takes its organ's own outputs along, 0.92 h per h [0.70, 1.17] | A602 post hoc |
| Mice: share of the outputs' swing kept: own clock only 0.54, brain clock only 0.32, no clock 0.06 | A598 |
| GTEx sudden deaths: outputs go with the clock of their own sample, L 0.92 [0.66, 1.29]; whether that is the organ or the library is not decided | A583 |
| Night work: muscle's own outputs leave the clock (12 men, one study) | A587 |
| Psoriasis: clock 1.0-1.5 h late, outputs 0.4 h | A487 post hoc |
| Lesion outputs follow the uninvolved skin's clock less than uninvolved outputs do: 0.58 [0.44, 0.74], 0.49 [0.13, 0.93] | A582 follow-up, A600 |
| Simple glucocorticoid, cold and heat scores are not specific | A268 |
| Genes bound by BMAL1 / CLOCK do not stay with the clock more than others; exploratory lead NFIL3, DBP | A595 |

So mice point to the own clock; the two informative human cases point the other way. The gap is in people.

## 2. Step 0: power and identifiability (gate for steps 1, 3 and 4)

1. **Estimator, two clocks.** With x1, x2 the two clock states and y the outputs, solve
   [S1, D; D*, S2] [a; b] = [E y x1*; E y x2*]. S1 and S2 are the *shared* clock variances (measurement noise removed, as `S_x`
   in `common/clock_outputs.py`), D the covariance of the two clocks. `A582/scripts/pairs_instrument.py` already computes every
   moment. A three-term version adds a cue activity.
2. **Trap 1, unequal noise.** With raw variances the better-measured clock wins even if it drives nothing. Simulate with
   reliabilities 0.3 to 0.9, unequal between the clocks.
3. **Trap 2, shared library.** Outputs and own clock come from one sample, so tissue quality and cell mix favour a. Simulate a
   library factor; judge a against 200 expression-matched companion programmes.
4. **Simulated truths:** all own, all body, half and half, all cue; real sample tables, real noise.
5. **Gate per test:** bias <= 0.1; 95 % intervals cover >= 0.90; power >= 0.80 to tell all-own from all-body. Else not run, and
   written as "too little power", never as a result.
6. **Before any simulation is trusted:** duplicates across all skin series with `A597/scripts/shared_samples.py`.

## 3. Step 1: lesion outputs against both skin clocks (main human test)

**Data.**

| set | pairs | role |
|---|---|---|
| A582 follow-up (555) and A600 (105) | 660 | estimate only, post hoc: a and b are nearly fixed by numbers already reported |
| baseline of the A601 trials: psoriasis GSE11903 15, GSE136757 30, GSE137218 14, GSE145127 6, GSE197056 35, GSE283313 18, GSE51440 19, GSE69967 12 | 149 | confirmation |
| same, atopic dermatitis: GSE133385 30, GSE137430 38, GSE27887 7, GSE58558 16, GSE59294 7 | 98 | confirmation |

- GSE106992 is left out (same samples as GSE30999). The 247 are counts before the duplicate check and before quality filters.
- **Not fully blind:** the own-clock link of lesions in these trials (A601) and clock offsets of some of them have been seen. The
  two-clock reading has not.
- Cohorts whose two clocks correlate near 1 carry no information and get no weight (e.g. GSE201827 0.99 as measured).

**Tests** (shared outputs, 10 axes of cell mix removed; as measured shown beside it).
- **Primary:** a - b in lesions, in units of the uninvolved skin's gain, over the confirmation set; 95 % interval over pairs, and
  outside the companions' central 95 %.
- **Control:** the same in uninvolved outputs (own = uninvolved, other = lesion).
- **Secondary:** each disease; both sets together; without NR1D1.

| result | reading |
|---|---|
| a - b > 0 beyond companions | lesion outputs obey the lesion's clock |
| a - b < 0 beyond companions | they obey what the rest of the person's skin shows (body time or cues, not separable here) |
| both a and b above 0 | two inputs, shares given |
| a and b both near 0 in lesions, not in uninvolved skin | outputs disconnected from both clocks |
| interval includes 0, or inside companions | not decided |

## 4. Step 2: does a weaker clock give weaker outputs? (supporting)

Weaker clock with weaker outputs is not proof: a lost cue weakens both. Two things are informative: what outputs keep when the
clock is near 0, and whether the slope depends on *why* the clock is weak.

- **Mice, known hours (post hoc, values seen):** outputs kept against clock kept, over the arms of A581, A598 and A602
  (`kept.csv`, `arms.csv`), errors in both axes, studies as random effect. Two groups: clock lost by knock-out, clock weakened by
  a cue (constant light, no feeding rhythm). Same line in both: the clock carries the outputs. Outputs lower under lost cues at
  the same clock: the cues add their own part.
- **People:** one untimed sample has no measurable amplitude. Use the spread between persons of a group: outputs' daily variance
  against the clock's, over GTEx organs and disease cohorts, at a common host spread (d*) or on z2 / psi. Balance on death type,
  age and cohort by matching. Descriptive.

## 5. Step 3: transcription factor activity (MARA-like)

**Model.** Expression of all genes = motif or binding table x factor activity per sample (ridge, penalty by cross-validation).
Clock genes, the tested outputs and known clock-like genes are left out of the fit, so activities are not circular.

| group | factors |
|---|---|
| clock | E-box (BMAL1 / CLOCK), REV-ERB / ROR element, D-box (DBP, TEF, HLF, NFIL3) |
| cues | glucocorticoid receptor; HSF1 (temperature); SRF, CREB (acute signals); PPARA, FOXO (feeding) |
| inflammation, as covariates | NF-kB, STAT3 |

**Inputs.** Mouse ChIP-Atlas tables are on disk (`reference/chipatlas_targets/mm10`). The human folder is empty: fetch human
binding tables and a promoter motif table, with a provenance entry, before registration.

**Gate: does an activity measure its factor?**
- Glucocorticoid receptor rises in the 38 patients with fat biopsies before and after dexamethasone (GSE320593, A343);
  FKBP5, TSC22D3, ZBTB16 and KLF9 are left out, so it is not the A343 result again.
- E-box and D-box activity lose their daily swing in clock knock-outs (A598 series).
- A factor that fails is not read.

**Tests.**
- **Primary (pairs of step 1):** the clock's factors go with the lesion's own clock more than glucocorticoid activity does:
  (a - b) of the clock's factors minus (a - b) of the glucocorticoid receptor > 0. The clock's side is the mean of E-box and D-box
  (user, 2026-12-24: E-box added), each in units of its own link in uninvolved skin; one that fails its gate is left out, before
  scoring. One test, so no extra correction.
- **Each alone (secondary, Holm over the two):** E-box against glucocorticoid, D-box against glucocorticoid. They can differ:
  E-boxes are bound by the clock itself, D-boxes by its products DBP, TEF, HLF and NFIL3, one step later. D-box is the A595
  lead; genes bound by BMAL1 / CLOCK showed nothing there.
- **Secondary:** the same in mice under inverted meals (A581) and in night-shift muscle (GSE106800), hours known.
- **Secondary:** adding glucocorticoid activity as the cue term: how much of b does it take over?

**Limits.** Motifs name families: the glucocorticoid element is shared with other steroid receptors, the E-box with MYC. Topical
steroids are used on these lesions; washout is noted per trial. PER1 and other clock genes are themselves glucocorticoid targets.

## 6. Step 4: cell types and organs

- **Cell types, healthy donors.** Outputs of one cell type against its own clock and that of the donor's other cells. Clock and
  outputs come from two random halves of the cells, so counting noise is not shared; cell mix is reduced, ambient RNA and donor
  quality are not. A599 showed too little power for disease against control; this asks only about healthy donors, pooled over
  atlases (`A599/output/check.csv`: 12 to 240 controls each), and must pass step 0 itself.
  **Primary:** own minus other cells > 0, beyond companions.
- **Organs, GTEx.** The A583 model plus a cue activity that passed step 3. Sudden deaths only; intensive care and slow deaths are
  shown on their own, not contrasted. Aggregates only.
- **Health against disease.** Only for classes that pass step 0. Inflamed skin is the one known exception; others are controls.

## 7. Step 5: genetics (PARKED 2026-12-24: the genotypes cannot be found; the user: "do what you can without them")

Kept for the case that they turn up. Without genotypes neither design can be run: public eQTL tables hold the mean effect of a
variant, not its interaction with a person's clock state.

- An ordinary clock-gene variant acts in every organ, the brain's clock included, so it does not separate a from b.
- **Design 1:** variants that change a clock gene in one organ only: do that organ's outputs change and others not?
- **Design 2, stronger:** variants inside an output's own binding site. Losing an E-box or D-box should weaken its link to the
  clock (genotype x clock state); losing a glucocorticoid site its link to glucocorticoid activity.
- **Access.** The user looked for the GTEx genotypes and could not find them (2026-12-24).
  Needed: the phased whole-genome VCF of v8 with its index; useful: the haplotype (allele-specific) expression tables. In a
  carrier of one copy, the two alleles share the same clock, cues and library, so design 2 is best read there.
- **Privacy.** Controlled access: outside the repository, readable by the user only, never printed or committed per donor;
  aggregates only.
- **Power.** Interaction effects are small. Power first, on the shortlisted variants; expected to be the weakest line.
- MuTHER: identical and non-identical twins share the clock state equally (A255), so large genetic effects on it are unlikely.

## 8. Decision rules

- Three primaries (steps 1, 3 and 4), Holm-corrected. Steps 2 and 5 support, they do not decide.
- "In people, outputs obey X" needs two of the three primaries to agree, one of them step 1 or the cell types of step 4.
  Otherwise: "two inputs, shares not decided".
- A failed gate or an interval that includes both answers is uninformative.
- Until then the paper keeps "in step with their tissue's clock", not "follow". No edit to the title, summary or `main.tex`.

## 8b. After A605 (2026-12-24)

Step 1 is scored: H605.1 passes, but uninvolved skin shows the same preference for the clock of its own sample, so own clock and
shared library are not told apart (`results_preliminary.md`, A605). What this changes:

- **The library is now the first problem.** Every later test needs outputs and clock from different samples, or a contrast in which
  the library cancels.
- **Two lesions of one visit:** outputs of one lesion against the clock of the other lesion and of uninvolved skin. GSE133477 has 39
  such persons; power first, search for more series.
- **Step 3 moves up:** its primary compares two groups of factors in the same sample, so a factor common to both cancels. A quality
  factor that hits clock targets more than glucocorticoid targets would not.
- **Step 4:** halves of cells remove counting noise only; dissociation and donor quality stay shared.
- Rule of section 8: step 1 no longer counts as an "own clock" line by itself.

## 8c. After A606 to A609 (2026-12-24)

| test | result |
|---|---|
| A607 cell types, brain | outputs go with the clock of their own cells, plus a factor of the same sample; body underpowered |
| A608 brain, A609 GTEx: own departures round the circle | not shown; GTEx sudden deaths mostly not a moved clock; intensive care and slow deaths not decided |
| A606 glucocorticoid response | sudden deaths not decidable; intensive care: carries none of the link |

- **Step 2, mice (post hoc):** outputs weaken with the clock (0.79 and 0.76 per unit); cues add 0.13 to the shared outputs only.
- **By the rule of section 8** (two of three primaries, one of them step 1 or the cell types): not met. In people: outputs go with the
  body's time; whether an organ's own clock adds to it is not decided. "In step with their tissue's clock" stays.
- **Step 3 was redesigned** before registration: cue, clock and outputs from different organs, instead of factors against each other in
  one sample.
- **Two lesions of one visit (GSE133477, 39 persons):** not run. Scaled from A605 (227 pairs, half-width 0.15 on a - b) the
  half-width would be about 0.3 to 0.4, as large as the effect.

## 9. Order

| order | work | needs | stops if |
|---|---|---|---|
| 1 | duplicates, estimator, simulations (step 0) | nothing new | no test passes the gate |
| 2 | step 1 | step 0 | - |
| 3 | binding tables, dexamethasone and knock-out gates, step 3 | download | glucocorticoid, or both E-box and D-box, fail their gates |
| 4 | step 4, cell types, then organs | step 0; step 3 for the cue term | power below 0.80 |
| 5 | step 2 | existing tables | - |
| - | step 5 | parked, no genotypes | - |

**Code.** Put the two-clock estimator in `paper/common/clock_outputs.py`, factor activities in a new `paper/common/tf_activity.py`,
one folder per amendment in `paper/exploratory/`. Long runs through `paper/common/run.sh`.

## 10. For the user

1. Settled 2026-12-24: steps 0 and 1 are A605.
2. Settled 2026-12-24: E-box and D-box together against glucocorticoid in step 3; genotypes not found, step 5 parked.
