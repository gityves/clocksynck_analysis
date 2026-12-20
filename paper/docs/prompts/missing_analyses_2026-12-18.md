# Prompt: run the analyses the 2026-12-18 storyline still needs

You are the lead agent for the remaining analyses of the sccc paper. The storyline was agreed with the user on
2026-12-18. The title is *Circadian desynchrony in human disease is local, not systemic*, and the paper argues it from
before birth to death. Your job is to run the tests that the storyline lists as missing, under the project's
pre-registration rules, and report what they show, whichever way they fall. Do not change the storyline's framing,
title or abstract; report outcomes and propose wording changes for the user.

## Read first, in this order

1. `CLAUDE.md` (project rules: pre-registration, statistics, gene drops, covariates, long jobs, budget, git,
   controlled-access data). Every rule there applies; this prompt does not relax any of them.
2. `paper/docs/STORYLINE_2026-12-18.md`. In particular:
   - the "Tests for §N" block at the end of each section;
   - "New tests, in one list" (16 numbered tests; this prompt uses the same numbers);
   - Table 7.1 and its notes (per-cancer values and their sources);
   - the "Wording limits" under the abstract.
3. The memory index and the notes it points to, especially: machine budget, PI questions file, blinding purpose,
   failed pooled -> descriptive, gene-set null design, amplitude needs clock structure, shape-limited A507/A509,
   paper title and framing, Phase 8 needs PI review.
4. For each test, the results_preliminary.md (RP) entries of the amendments it builds on (named below), including
   errata. The lung de-duplication erratum (RP, "Erratum (2026-12-01) to A401-A453") changes many tumour numbers:
   always use post-erratum outputs.

## How to work

- **One amendment per test**, written in `paper/docs/registered_experiments.md` and committed before any of its data
  are scored. Amendment numbers are shared with other sessions: grep the last number (A510 on 2026-12-18) right
  before appending. Audits (tests 1 and 16) are registered as audits, not hypotheses.
- **Power note before scoring** for every hypothesis: detectable effect, decision rule, and what each outcome would
  mean for the storyline sentence it serves. If the design is not powered, record "not decidable" and stop that test.
- **Specificity on the same permutations or bootstraps**: the K11 fit-free gene-set families (compass default) and,
  where the storyline cites them, matched and responsive companions. A failed gate is uninformative, never
  "decoupled". Compare coupling across groups only at a common host spread (d*) or on z2 / psi.
- **Core loop**: read every claim on the 14 genes and on the core loop. Attribute a difference to PER1, PER2 and NR1D1
  only through the registered paired 14-minus-core test; otherwise write "not decided: precision or the removed genes".
- **Covariates that change rhythm strength** (death type / Hardy, ventilation, cohort, RIN, age, purity in tumours):
  match or stratify on them when they are unbalanced between the groups compared, and report pooled against matched.
- **Use the clocksync public API** (`clocksync.compass`, `clocksync.pool`, `clocksync.pairwise`, ...). Stage 1 is LR'
  since A510. If a tool useful to future users is missing, add it to clocksync with a test.
- **Long jobs** (> 20 min) only through `RUN_CAP_GB=<gb> paper/common/run.sh <script>`, detached, with
  `paper/common/watch_jobs.sh` running; check outcomes in `paper/results/logs/jobs.tsv`. Budget: at most 20 workers
  and about 100 GB summed caps at any time, at most 6 workers per amendment. Never pgrep / pkill by pattern.
- **Subagents**: delegate well-defined pieces (data assembly, a power simulation) to Sonnet 5.5 agents with a precise
  brief. Verify every number they report against the output files before it enters RP or the storyline.
- **Reporting**: each scored test gets an RP entry (heading with date, blinding status, verdict; table; reading;
  `<!-- src: ... -->` line). Numbers in text come from output tables only. Label every result C / R / D / E as in the
  ledger. A failed pooled test is shown descriptively per subgroup, not dropped.
- **Controlled access**: GTEx times of death and protected phenotypes are aggregates only; never print, write to RP or
  commit per-donor rows.
- **Stop and ask** (write to `paper/docs/PI_QUESTIONS.md` and pause the dependent work) when a result would change a
  claim in the abstract, when a registered rule turns out to be unworkable, or when a choice belongs to the user or
  the PI. Never start Phase 8 (figures, naming, tutorials). Nothing outward-facing (emails, access requests).
- **Commit** each amendment before scoring and each scored entry after verification, with the attribution lines; do
  not commit other sessions' files. If `git push` is refused, leave it to the user.

## The tests, in order

### Batch A: blocking (do first)

**Test 1. LR' reruns (audit).** A510 switched compass stage 1 from signed C to LR'. The anchor set changes in seven
A478 runs: c4 colon C-DC and R-DC, e1_icu_timed, e2a ibd rectum, e6_brain_death, p23 colon, p23 heart.
- Rerun these seven in paper mode with the A478 drivers (`paper/exploratory/A478_full_rerun`), recomputing detection
  bounds and iota under LR'.
- Report every compass word that changes, against the A478 / A479 / A505 readings, in one table.
- This sets the Figure 5 wording for intensive care (timed) and brain death, and the IBD rectum row. If the
  intensive-care "quieter" or the brain-death direction changes, stop and ask.

**Test 16. A403 / A426 after the lung de-duplication (audit).** A403's LUAD unit holds copies of 14 patients and
A426 was not fully independent of A403 (RP erratum, "Not rerun, affected"). Rerun A403 and A426 with the fixed
`a401.dedup`, or show that no number moves. Scripts: `paper/exploratory/A401_cancer_timekeeping/scripts/
{a403_a405_score.py,a403c.py,a426.py,a426_data.py}`. The S6 per-cancer hot / cold forest waits for this.

**Test 2. Per-cancer classification of cancer cells (registered).** The classes in Table 7.1 (coupled, detached,
unresolved, not beyond gene sets, unpatterned) were assembled post hoc from A447, A423 and A478 E3 / A509. Register
and score them in one design:
- Units: purified (less-aberrant-excluded) cancer cells per cancer, on the tumour-stroma host, as in A423.
- Readout: compass with LR', the half-sample shape interval (A509) and the detached rule (clock-shaped, beyond the
  gene sets, coupling upper bound < 0.30, not shape-limited); and the pooled per-cancer reading across cohorts with
  `clocksync.pool` ("detached (pooled)").
- Register the class definitions, the multiplicity rule across cancers, and which interval governs (the A423
  bootstrap and the compass half-sample interval disagree for ESCA, upper bound 0.21 against 0.364): decide before
  scoring.
- Also register the pooled cross-cancer statement: coherent clock (beyond gene sets) with coupling bounded below 0.30
  (A388 pooled upper bound 0.247; A427 P3 bounded absent, I² 0). If it passes, it is the registered headline for §7
  and the per-cancer classes become its detail.
- Decides: STAD and ESCA detached, LUAD coupled (stays E unless an independent cohort exists, test 12), BRCA and OV
  ambiguous (test 7).

### Batch B: recommended, in this order

**Test 3. Tumour stroma: lost drive or noisier clock.** Split tumour against normal fibroblasts (and endothelium)
into shared rhythm and own noise, as A412 did for intensive care (`paper/exploratory/A412_icu_own_noise`), on the A387
data (`paper/exploratory/A387_tumour_full_model`) with K11 gene sets. Prediction from the oscillator frame: lower
shared rhythm at unchanged own noise ("quieter", as intensive care). Rising own noise would mean "noisier", a first
in the paper. This is the first registered check of the frame in disease: write the prediction in the amendment.

**Test 4. Glucocorticoid deficit against stromal loudness.** Across patients and cancer types, does the fibroblasts'
glucocorticoid-target deficit (A439, `paper/exploratory/A428_clock_levels_stress_cn/output/a439`) go with their
loudness ratio (A387)? A436 tested responsiveness against coupling, not the deficit against volume. Watch purity and
cohort as covariates.

**Test 6. Do the cancer-cell classes predict bulk pairing at equal purity?** Use the A138 bulk pairing plus the four
blind additions (A401: STAD, ESCA, HNSC, LUSC). Include a within-cancer purity forward model (pairing against purity
from compartment couplings and clock-mRNA weights) to resolve the purity signs of A138 H138.8 (the KIRC sign) and the
ESCA tension (bulk pairing 0.512 on 13 pairs against a detached-candidate cancer-cell clock). Runs after test 2.

**Test 7. BRCA and OV.** BRCA: ER+ against ER- cancer cells on cohorts outside A170 (`paper/exploratory/
A170_sc_breast_er`), pattern and coupling. OV: the pooled reading (coupling upper bound 0.114, pattern p 0.064) decides
whether it is detached or unpatterned. Can be folded into test 2 if registered there.

**Test 8. A488 replication.** Outputs follow the cancer cells' own clock (A488, A491) but the replication (A489) was
not interpretable. Find an independent cell-level set, and add the principal-component-removal check that A498
showed is needed (the patient-level PC1-3 axis). Code: `paper/exploratory/A488_cancer_outputs`.

**Test 9. Orthogonal-phase follower test.** In cancer-cell covariance, genes near 2.8 / 14.8 h against the clock
genes' 8.8 / 20.8 h axis: separates a one-axis artefact from a clock. Reviewer-proofing for the A441 coherence.

**Test 10. Composition-adjusted psoriatic delay.** Re-read the A347 delay with keratinocyte-state marker scores as in
A438 (`paper/exploratory/A438_fetal_composition`): a shift of the same cells against a mixture shift.

### Batch C: conditional or optional

- **Test 5** (only if the paper names a mechanism for the glucocorticoid deficit): HSD11B2 / HSD11B1 by compartment,
  the deficit against perfusion proxies (hypoxia score, abnormal-endothelium signature) and NR3C1. Note that normal
  epithelium inside the tumour loses less (-0.151), which argues against delivery alone.
- **Test 11** (only if Results state it): blood time genes against leukocyte composition, descriptive.
- **Test 14**: untimed lesion amplitude profile (A460 suggestion) for the core-loop caveat of the psoriatic delay.
- **Test 15**: fetal liver re-test, robust to composition and under LR'.
- **Test 17** (new, not in the storyline list): external alignment in chronic disease. The readout cancels a shift of
  the whole body against external time. Compare the host phase against the recorded hour of death between disease and
  control GTEx donors (T2D, ageing), with gene-set companions; re-tests the A234 ageing lead (+0.64 h per decade, not
  clock-specific). GTEx times of death: aggregates only.

### Not for you

- **Test 12** (LUAD independent cohort): data-limited; report only if such a cohort appears in `$SCCC_DATA`.
- **Test 13** (STARNET living organs): outward-facing access request, the user decides.

## Deliverables

1. Amendments committed before scoring; scored RP entries (and METHOD.md rows where a method changes).
2. In the storyline, for each scored test: update the evidence row and the "Tests for §N" status with the verdict and
   label. Do not rewrite the abstract, title or section titles; if an outcome should change them, propose the wording
   in `PI_QUESTIONS.md` or in your final report.
3. A short handoff note `paper/docs/MISSING_ANALYSES_STATUS_<date>.md`: per test, the amendment, verdict, label, the
   storyline sentence it supports or changes, and anything left undecided.
4. Update the memory handoff pointer to that note.

## Scope and time

Time is not a constraint (user, 2026-12-18): run every test in batches A and B, and the batch C tests whose condition
holds (tests 14, 15 and 17 unconditionally). Follow the order above where tests depend on each other (test 6 after
test 2), and run independent tests in parallel within the machine budget. Do not cut a power note, a specificity
companion or a verification step to go faster.
