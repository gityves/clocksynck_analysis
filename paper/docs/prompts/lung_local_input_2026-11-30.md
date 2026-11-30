# Prompt for the next agent: is the lung an organ with a strong organ-wide local input? (written 2026-11-30)

The lung stands out in many parts of the paper (claims ledger `paper/docs/PAPER_BUILD_2026-11-30.md`). The pattern was
collected after the fact, so it is **exploratory (class E) in origin**. The tests below can still be registered on
readouts nobody has seen.

## What has been seen

| where | lung | others |
|---|---|---|
| Adult GTEx organs (A294, 27 tissues, `exploratory/A294_floor/output/tissues.csv`) | own term 3.90, 2nd highest; coupling 0.443, 25th of 27; log own / matched 1.54, 2nd | |
| Cell types within an organ (A437) | one phase, tighter than random genes, 0 of 100 sets as tight | liver, kidney, colon 31-44 % |
| Intensive-care organ order (A317 note) | agreement 0.678, falls to 0.466 without lung | |
| Brain death (A332 D2) | about 1 h earlier; unstable across gene sets | |
| Mouse, inverted feeding (A111) | moved 1.6-2.5 h (with heart, kidney) | liver about 11-12 h |
| Before birth (A243, A438) | robust signal layer | liver not robust |
| Tumours (A423, A440, A447) | lung adenocarcinoma cancer cells track the tumour host's time | |
| Tumours (A439) | lung cancer cells keep the glucocorticoid programme: -0.09 | fibroblasts -0.61 |

Composition: the myeloid RNA share is 41 % in lung against 3.3 % or less in most organs (A442 post hoc).

## Hypothesis to register

The lung's large own term is not cell noise. It is an **organ-wide local input**, not the body's common time, which all
lung cell types share: glucocorticoid or immediate-early signalling, ventilation and oxygen, inflammation, or the dying
process.

Four alternatives come first, and each test must be able to show them:
1. **Power.** Lung often has the most samples.
2. **Composition.** Alveolar macrophages.
3. **Agonal state.** GTEx lungs carry ventilation and death artefacts.
4. **Selection.** The pattern itself was cherry-picked.

## Working rules

Same as `prompts/tumour_transition_2026-11-30.md`:
- Read `CLAUDE.md`, your memory index, ledger A1 and A3, and the RP entries of A294, A317, A437, A442 and A136.
- **One amendment per test**, committed before scoring. Run `grep -n "^## A4[5-9][0-9]"` right before you append:
  numbers are shared with parallel sessions.
- **Power stage first.** Score once, after a scrambled-input code check.
- **Companions** (matched and responsive) on the same resamples. Gene-drop null with any core-loop readout.
- **Covariates are balanced by matching, not regressed**: Hardy class / ventilation, age, sex, ischaemic time, RIN.
- **Long jobs** through `RUN_CAP_GB=30 paper/common/run.sh`, at most 6 workers.
- **GTEx time of death and protected phenotypes** (`data/Gtex_phenotypes/`, including ventilation duration): aggregates
  only; never print, write or commit per-donor rows.
- **Results** go to RP with blind status and a src comment. Do not edit the ledger, abstract or plan: propose wording to
  the user. Report to the user after each test.

## L0. Is "lung is different" an effect or a sample size? (descriptive, no registration, no new clock value)

Tabulate from the existing output CSVs, for every row above:
- the lung effect size with its interval, against the other organs' sizes;
- the number of samples or patients;
- the lung's rank on effect size and on n.

If lung stands out on n and p but not on effect size, say so: the remaining tests then lose priority. Report this
first.

## L1. Does the lung's excess own term survive without the dying process? (GTEx, register first)

- **Statistic.** The lung's own term relative to its matched companions (the A294 log own / matched ratio) in violent
  fast deaths (Hardy 1) only, against ventilator cases (Hardy 0).
- **Design.** Matched within cohort on age, sex, ischaemic time and RIN. Within ventilator cases, also report against
  ventilation duration in matched strata (aggregates only).
- **Readouts.** Every other organ goes through the same pipeline as a reference.
- **Prediction to fix.** If the excess is agonal, lung falls to the organ median in fast deaths. If it is organ-wide
  input, lung stays in the top three.
- **Composition.** Add a sensitivity analysis that removes the myeloid / macrophage axis, reusing the A323 composition
  model.
- **Seen.** A294's all-donor values. **Blind.** Every Hardy-stratified lung value: check this and say so.

## L2. Is the lung's own term shared with a local signalling programme? (GTEx, may join L1's amendment)

- **Statistic.** Across donors, correlate the lung's deviation from the person's host (its residual clock state) with a
  lung glucocorticoid programme score (the A136 set) and an immediate-early score.
- **Comparisons.** The same statistic in each other organ, and on companions' residuals in lung.
- **Prediction.** Lung's correlation is beyond companions and above the organ median.
- **Death type.** Report fast deaths and ventilator cases separately.
- **Seen.** Check A136 and A275 for any lung residual-programme values already computed, and list them in the
  registration.

## L3. Is the lung's deviation from the body shared by its cell types? (single cell, inventory first)

- **Inventory (no clock value).** Find a single-cell or single-nucleus dataset with lung and at least two other organs
  from the same donors (the A429 / A442 census sources, Tabula Sapiens or others already in `$SCCC_DATA`). Report
  donors and cell types per organ to the user before registering. New downloads are outward-facing: ask first.
- **Test (if at least about 8 donors).** Per organ, take each cell type's offset from the multi-organ host. Compare the
  between-type correlation across donors of these deviations: lung against other organs and against companions.
  - Organ-wide input predicts deviations that are correlated across lung types.
  - Noise predicts independent ones.
  - Respect the CLAUDE.md pair-phase rule: random sets also share same-person structure, so the comparison is against
    companions, not against 0.

## Report

For each test, report:
- the amendment and its power;
- the verdict;
- the numbers, with their CSVs;
- the class (A1).

Say which alternative it supports: power, composition, agonal state, or local input. Propose at most two sentences for
the Discussion. If L0 shows lung's distinctiveness is mainly sample size, stop after L0 and report.
