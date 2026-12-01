# Prompt for the next agent: duplicated lung patients (erratum) and the obesity coupling lean (written 2026-12-01)

Two independent tasks from the claims ledger (`paper/docs/PAPER_BUILD_2026-11-30.md`, A7 gap 12 and row 4.3). Do them
in order. Report to the user after each. Do not edit the ledger, the abstract or the plan: propose wording.

Read first:
- `CLAUDE.md`: pre-registration, statistics, covariates, gene drops, long jobs, controlled access, git.
- Your memory index.
- Ledger sections A1 (classes C / R / D / E) and A3.
- The RP entries of A401, A423, A441, A447, A453, the T3 inventory note, A164 and A450.

Working rules (as in `prompts/tumour_transition_2026-11-30.md`):
- Commit before scoring.
- Run `grep -n "^## A4[5-9][0-9]"` right before you append (numbers are shared with parallel sessions; A454 was the last
  on 2026-11-30).
- Power stage first; score once, after a scrambled-input check.
- Use companions on the same resamples.
- Long jobs through `RUN_CAP_GB=30 paper/common/run.sh`, at most 6 workers.
- GTEx phenotypes (BMI, T2D, time of death): aggregates only; never print, write or commit per-donor rows.
- Results go to RP with blind status and a src comment.
- Commit each step with the attribution lines. If the push is blocked, leave it to the user.

## Part 1. Erratum: the lung pools count 14 patients twice (gap 12)

**What is known.** The T3 inventory (`exploratory/A401_cancer_timekeeping/output/t3_luad_inventory/`) found 5 Kim
(GSE131907) and 9 Wu (GSE148071) patients in two lung units: `lung_mixed` and the LuCA LUAD unit. Their generic patient
ids escaped the A401 deduplication (`scripts/a401.py`, the `GENERIC_ID` rule near line 868). The A401-A447 lung counts (82
LUAD, 35 lung_mixed) include them.

**Step 1 (no clock value).**
- Confirm the duplicates from expression identity, not ids alone: identical or near-identical genome-wide pseudobulks for
  the same compartment.
- List every amendment and output that used both units, and the pooled statistics that pool across cancers. At least:
  A401, A423, A440, A441, A446, A447, A448, A453 and the T3 numbers.
- Fix the deduplication in `a401.py` (and any copy of it), keeping one record per patient with the A388 > GEO > Census
  priority. Add a test.

**Step 2 (an erratum rerun, not a new hypothesis; no registration needed beyond an RP erratum entry).**
- Rerun the affected statistics with the fixed deduplication, same seeds and settings.
- Report old and new values side by side: lung counts, the LUAD and lung_mixed rows, and the pooled values.
- Flag any registered verdict that changes: a PASS that becomes a FAIL, or an interval that now crosses its line.
- The LUAD exception numbers (A423 c_HIGH 0.560, A447 C 0.730 / c 0.290, A453 +0.12) must be restated from the rerun.
- If a rerun exceeds 20 min, run it through `run.sh`.

## Part 2. Obesity: is the coupling lean a loss of drive, more own noise, or a phase offset?

**What is known (class R: all seen).**
- **A164 H164.2.** BMI >= 30 against < 25, metabolic organs, pooled module d*. The original equivalence was 0.004
  (-0.081 to 0.089).
- **A450 RIN rematch.** -0.122 (-0.209 to -0.036): not decidable, leaning towards lower coupling.
- **A380 detection bound for an obesity phase offset.** Widened from 0.4-0.8 h to 1.1 h after the rematch.

Lower coupling c = S / (S + 2 psi) can come from three causes. Only the third is internal desynchrony in this project's
sense (a phase offset between compartments):
- a smaller shared gain S (the organ is driven less);
- a larger own term psi (the organ follows less faithfully);
- a constant phase offset of the metabolic organs.

**Step 0 (descriptive, before registering).** On the A450 rematched sets, report:
- what drove the change from 0.004 to -0.122: which donors left, and the BMI, age, Hardy class and RIN of kept against
  dropped cases (aggregates only);
- whether the lean is carried by one organ: leave one organ out (descriptive).

Report to the user before registering Step 1.

**Step 1 (register first).** On the A450 rematched obese / lean sets, split the coupling change into gain and own noise:
- the change in z2 (gain on the host) and in psi, per metabolic organ and pooled, at a common host spread;
- the mean phase offset of the metabolic organs against the person's other organs (A380 statistic);
- companions on the same resamples;
- core loop with a registered gene-drop null.

Fix the decision rule in advance, with an equivalence margin for each readout from the power stage:
- **drive** if z2 falls beyond companions and psi stays inside its margin;
- **own noise** if psi rises beyond companions and z2 stays;
- **offset** if the mean offset excludes 0 beyond companions;
- otherwise, not decidable.

If the power stage cannot decide any branch at the rematched n, stop and report.

**Context for the proposed wording.**
- Obesity and high-fat feeding damp the liver clock in mice (Kohsaka 2007, from memory; check it before citing). That
  paper predicts a drive or amplitude change, not a phase offset.
- A "drive" verdict would join intensive care and tumour stroma as a volume or coupling change without a time change.

## Report

For each part, report:
- the numbers, with their CSVs;
- the class (A1);
- which ledger rows change;
- your proposed wording.

For Part 1, list every number in the ledger and in the abstract proposal that the rerun changes.
