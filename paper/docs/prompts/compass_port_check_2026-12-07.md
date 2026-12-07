# Handoff: port check of `clocksync.compass` against the old results (2026-12-07)

**Goal.** Run the new entry point `clocksync.compass` (public API only, as a new user would) on the results of
the summary slide (`paper/presentation/scripts/compass_hallmarks.py`) and on the positive controls. Check whether it
returns the same calls. For every difference, decide whether the new pipeline or the old analysis is at fault.
This is a consistency check of known results, not a new claim.

**Rules (CLAUDE.md applies in full).**
- **Register first.** Before running anything, register a short amendment in `paper/docs/registered_experiments.md`. It must
  fix, per example, the expected compass call and what counts as "agrees". The ledger value from the table below must
  fall inside the compass interval, or the call must match. Mark the amendment NOT BLIND: every old value is known.
- **Use compass the way a new user would.** Call `cs.compass(...)` with defaults unless the old design needs an
  option (anchors, strata, `pairs`, `times`). Log every friction point: missing option, unclear message, slow stage,
  confusing output. Ease of use is half of the check.
- **Controlled access.** GTEx times of death, phenotypes and per-donor rows stay local. Report aggregates only.
- **Long runs.** Use `RUN_CAP_GB=.. paper/common/run.sh`, at most 6 workers, and run `watch_jobs.sh`.
- **Numbers.** In the report, take every number from output files.
- **Folder.** `paper/exploratory/A4xx_compass_port_check/` (scripts/, output/).

## Examples (summary slide) and their sources

Ledger: `paper/docs/PAPER_BUILD_2026-11-30.md` (row numbers below); details in `results_preliminary.md`.

| # | Slide call | Old result (ledger) | Data and old script to find | compass readout to compare |
|---|---|---|---|---|
| 1 | quieter: intensive care | 3.3 (A412): drive about 1.9-fold lower, own noise unchanged (kappa -0.054); 4.1 (A315, A335, A349): clock volume lower, Q* +0.404 (14 genes) | GTEx, ventilated vs fast deaths, multi-organ (A315 / A412 scripts) | stage 4 per organ: quieter, own noise not called. Body-wide: the GTEx results use deaths round the clock, so the untimed shared rhythm should be callable (both arms cover the day, A465 gate open); also run with `times` (time of death) for the timed body amplitude |
| 2 | unpatterned: lymphocytes, fetal heart | 2.2 (A281, A287): lymphocytes carry no readable clock; A243: fetal heart fails (adrenal, lung and liver pass) | GTEx / single-cell atlases of A281 / A287; fetal cohorts of A243 | stage 1 pattern: "not detected", with the bound text (smallest clock detectable); adrenal, lung and liver clock-shaped |
| 3 | detached: cancer cells | 5.3 (A441): coherence C 0.432 vs fibroblasts 0.806; A440: z2 near 0 outside LUAD; LUAD aligned | A401 / A423 pooled cancer-cell frames (`A401_cancer_timekeeping/scripts/a441.py`, `a440_sc.py`) | stage 1 clock-shaped beyond gene sets; stage 3 `detached` (coupling upper bound < 0.30) outside LUAD; LUAD not detached. The word carries the regulator limit (A469) |
| 4 | shifted: psoriatic lesions | 4.5 (A183, A347, A451): lesions about 1 h behind uninvolved skin of the same person (core loop) | GSE154200 and the A347 / A451 series | stage 4 offset call (later), with size near 1 h |
| 5 | steady: chronic disease | 4.3 (A164, A233, A235, A379-A382): T2D, hypertension, IHD, COPD, depression, smoking steady. Obesity is no longer equivalent after the A450 RIN rematch | GTEx with phenotypes (controlled access) | stage 4 "steady" within margins, with the printed limits. Match on Hardy / age / RIN as the old analyses did (CLAUDE.md covariate rule) |
| (6) | reordered: brain death | 4.2 (A317): arrangement changes clock-specifically | GTEx | arrangement stage. Port it last; it stays descriptive |

**GTEx sampling.** Every GTEx result above (examples 1, 5, 6) was read on deaths round the clock, not hospital hours:
use all deaths and pass `sampling` accordingly. Only A123b below restricts to deaths 08-18 h on purpose (the
working-hours test).

## Positive controls

| Control | Old result | compass readout |
|---|---|---|
| A129: hepatocyte Bmal1 knockout (mouse) | liver decouples, d* -0.287 (-0.411 to -0.118) at a common spread; companion organs null | stage 4: liver less coupled; other organs steady |
| A111: Manella daytime feeding, Xin replication | liver offset moves; Xin untimed offset changes track timed ones (Fisher-Lee 0.988, exact p 0.042) | stage 4 offsets: liver shifted; check against the timed truth |
| A123b: GTEx organ map in working hours | untimed organ offsets match the timed truth, circular r 0.945 (deaths 08-18 h) | stage 3 offsets vs the timed offsets |
| A273 / A279: mouse colon and aorta cell types | untimed pairwise offsets unbiased (aorta median error 0.30 h, slope 1.04) | stage 3 offsets vs timed |

## When compass differs: triage, in this order

1. **Input or design.** Is it the same data and design as the old run? Check donors, compartments, anchors, gene set
   (14 genes vs core loop), waveform, strata, matching. Reproduce the old design inside compass before going further.
2. **Intentional change since the old run.** Is the difference one of the A464-A469 changes listed below? If so,
   note it as expected, give the reason, and leave it.
3. **Neither.** Run the old script and compass on the identical table. Then trace the stage where they part
   (fit, permutation, null, multiplicity, wording) and decide which one is wrong. A bug in compass gets a failing test
   and a fix in `clocksync`. An error in the old analysis gets an erratum entry in `results_preliminary.md`.

Intentional changes since the old results (see `COMPASS_PORT_PLAN_2026-12-05.md` and A464-A469 in
`results_preliminary.md`):
- gene-noise floor (`extra_poisson="estimate"`) for the anisotropy gate;
- gene-set rule R2;
- BH / Holm tiers;
- "aligned" label permutation;
- phase-spread flag, which names the readouts that need equal spread;
- untimed body-wide amplitude only when both arms cover the day, otherwise "not determinable" (A465), and the timed
  body amplitude with `times`;
- coupling losses in contrasts are listed by component (host-locked amplitude, own noise, loudness), with no mechanism word
  (A467);
- per-compartment `detached` reading (A469, kept by user decision);
- body-level coupling verdict "less coupled" instead of "detached".

## Report

Write a table with one row per example and control:
- old value;
- compass value with its interval;
- agrees (yes / no);
- for each "no", the triage outcome and its evidence.

Add a list of friction points. Do not change the ledger or the slide; the user decides.
