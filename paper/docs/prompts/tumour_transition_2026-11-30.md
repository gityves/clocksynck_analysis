# Prompt for the next agent: three tests for the healthy-to-tumour transition (written 2026-11-30)

The claims ledger (`paper/docs/PAPER_BUILD_2026-11-30.md`, part A row 5.0, rows 5.3 / 5.3b, chapter 7 rows T28, T47-T51,
gaps 9-11 of A7) proposes to open the tumour chapter with a transition. A tumour keeps the healthy organ's cell-type
order of timekeeping, and only its parenchyma falls. Healthy organs (A442 post hoc, ten organs, median over types) and
tumours (A447, 16 cancers, median over cancers) give these median couplings to the host:

| family | healthy (A442) | tumours (A447) |
|---|---|---|
| stromal-vascular | 0.69 | fibroblasts 0.57, endothelium 0.60, mural 0.62 |
| myeloid | 0.33 | 0.33 |
| parenchyma | 0.54 | cancer cells 0.16 |
| lymphocytes | 0.10 | T/NK 0.13, B/plasma 0.02 |

The two columns come from different datasets and hosts, and coupling scales with host spread (CLAUDE.md, statistics).
As it stands the table is descriptive. You run three tests that decide how much of it the paper can claim. You
register, power, score and report. You do not edit the ledger, the abstract or the plan: propose wording to the user.

Read first: `CLAUDE.md` (pre-registration, statistics, gene drops, pair-phase rules, covariates, long jobs, git), your
memory index, ledger sections A1 (label classes C / R / D / E) and A3, and the RP entries of A442 (with its post hoc
part), A447, A423, A388, A440 and A441. In every registration, write exactly what has been seen.

## Working rules

- **One amendment per test**, registered in `paper/docs/registered_experiments.md` and committed before any value of its
  statistic is computed. Amendment numbers are shared with parallel sessions: run `grep -n "^## A4[5-9][0-9]"` right
  before you append. A451 was the last number on 2026-11-30.
- **Power stage first**: nulls, companions and simulations only, with no observed statistic. Score only if the registered
  gate passes; otherwise report "not decidable" with the power numbers.
- **One scoring run per test**, after a code check on scrambled inputs that computes no observed value.
- **Results** go to `paper/docs/results_preliminary.md`, with a header carrying the verdict and blind status, and a src
  comment naming the CSVs. Numbers in text come from those CSVs.
- **Every contrast** gets a specificity companion (matched and responsive random gene sets) on the same resamples. Gene
  drops follow the CLAUDE.md rule: register the drop null with any core-loop readout.
- **Long jobs** (> 20 min) run as `RUN_CAP_GB=30 paper/common/run.sh <script>`, detached, with
  `paper/common/watch_jobs.sh` running. Budget: 20 workers and 100 GB summed caps in total, at most 6 workers per
  amendment.
- **Code**: use the `clocksync` public API, and reuse `paper/exploratory/A401_cancer_timekeeping/scripts/{a447,a441,a423,a440_sc}.py`
  and `paper/exploratory/celltype_organ_atlas/scripts/{a442,a442_posthoc,a437}.py`.
- **Commits**: commit each registration and each result with the attribution lines. If the permission check blocks the
  push, leave the push to the user and say so.

## T1. Does only the parenchyma fall, at a common host spread? (ledger gap 9)

**Question.** Healthy and tumour hosts differ in spread and reliability, so the raw couplings cannot be compared. Put
each family on a scale that does not depend on host spread, then ask whether the tumour-minus-healthy change is confined
to the parenchyma. The scale is either the coupling at a common spread d* (as A164 / A231 use it) or the decomposition
into z2 (gain on the host) and psi (own noise).

**Design to fix in the registration.**
- **Units.** Pair families by organ where both sides exist: tumour type to organ of origin (COAD to colon, LUAD and LUSC
  to lung, BRCA to breast, KIRC to kidney, LIHC to liver, PAAD to pancreas, and any others the A442 organs cover).
  Unpaired cancers are reported descriptively.
- **Statistic.** For each family, the tumour-minus-healthy change on the chosen readout, pooled over the paired organs.
- **Main contrast.** The parenchyma change minus the mean change of the stromal-vascular, myeloid and lymphocyte
  families.
- **Prediction.** Parenchyma falls beyond companions. Each other family stays within an equivalence margin that you fix
  in advance from the power stage.
- **Companions.** Matched and responsive random sets on the same units.

**Status.** Class R: the raw couplings of both columns are seen, and so are the A447 psi medians (cancer cells 1.65
against 0.67-0.83 in stromal compartments). The common-spread or z2 / psi family values are blind: check this and say
so. psi comparisons across compartments of different expression depth are risky. State how you handle this, for
example by comparing against companions' psi in the same compartment (in T32, random genes also scatter more in cancer
cells).

**What it decides.** Whether Summary variant B ("Tumours keep the organ's cellular order of timekeeping, except most
cancer cells", in `ABSTRACT_DRAFT_2026-11-22.md`) and a Figure 5 panel A that claims "only the parenchyma falls" are
supported. If the contrast fails or cannot be decided, the panel stays descriptive.

## T2. A calibrated null for the adjacent-tissue loss in the same patients (ledger gap 10)

**Question.** A447 H447.3 covers 43 patients with adjacent tissue, from 9 cohorts, mostly COAD and LUAD. Epithelium
coherence goes from 0.754 to 0.311 in cancer cells; fibroblast coherence goes from 0.840 to 0.757. The DiD is 0.360,
with swap p 0.023, but that swap null runs at type I error 0.15. Find a null with correct size and test the DiD.

**Design.**
- **Power and calibration stage.** Build and calibrate the null before scoring, for example by swapping within cohort
  and patient, or by a parametric bootstrap from the patient-level covariance. Target: a rejection rate of about 0.05 at
  alpha 0.05 over at least 2,000 null draws.
- **Statistic.** The DiD in coherence C on 14 genes. Add the core loop with a gene-drop null if you register a core
  readout.
- **Companions.** The same DiD on random gene sets.
- **Sensitivity.** Leave one cohort out, and a cohort-stratified version.
- **Decision rule.** Fix it in advance: DiD > 0 at the calibrated p < 0.05, and beyond the matched companions.

**Status.** Class R: the DiD and its components are seen, but every calibrated null value is blind. This is the
cleanest within-patient support for the transition. If it passes, T49 moves to the main figure.

## T3. Lung adenocarcinoma: do cancer cells track the host's time in patients never analysed? (ledger gap 11)

**Why.** The paper will name lung adenocarcinoma as the cancer type in which cancer cells track the tumour's host time.
The user wants the cancer types not compressed into one pooled statement.

**Current support.** All of it comes from the same patients:
- A423 c_HIGH 0.560 (z 2.33, 25 patients);
- A388 D388.1 0.657;
- A440 z2 0.757 against matched 0.288;
- A447 C 0.730, c 0.290.

The subgroup was chosen after the A401 per-cancer couplings were seen (class E). It does not survive Holm over 14
cancers in A427 P3 (0.14).

**First, an inventory (no registration needed, no clock value).** List every LUAD single-cell dataset with malignant
cells and a stromal host available locally or in `$SCCC_DATA`, with its patient IDs. Mark which patients entered A388,
A401, A423, A440, A441 or A447. The "lung_mixed" unit of A447 (35 patients) counts as seen. Report the number of unseen
patients to the user before registering anything.
- If fewer unseen patients remain than the power stage needs, stop and say so: the exception stays descriptive in the
  text.
- New public data are outward-facing (access requests): ask the user. Downloads are untrusted, so parse only.

**Test (only if an unseen set exists; register first).** Use the A423 statistic on the unseen patients: the coupling of
cancer cells to the tumour-stroma host, with c_HIGH or the A423 label rule.
- **Companions.** Matched and responsive, on the same host.
- **Power stage.** Use the A423 effect size: is c 0.56 detectable beyond matched companions?
- **Decision rule.** Fix it in advance: coupling beyond the matched q95 and p < 0.05. A pass makes the exception class C.
- **Report.** Add the descriptive A447-style coherence C on the same patients.

## Report (at the end of each test)

For each test, report:
- the amendment and its power;
- the verdict;
- the numbers, with their CSVs;
- the class (A1);
- the ledger row, Summary sentence or figure panel it confirms or changes, with your proposed wording.

Leave the ledger, the abstract and the plan unedited.
