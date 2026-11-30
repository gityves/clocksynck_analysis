# Prompt for the next agent: close the three cheap gaps of the claims ledger (written 2026-11-30)

You close three gaps found while building the claims ledger (`paper/docs/PAPER_BUILD_2026-11-30.md`, section A7,
ranks 1-3). Each one checks a claim that is planned for the Summary or a main figure. You register, power, score and
report; you do not edit the ledger's part A, the abstract or the plan. Report to the user at the end of each gap.

Read first: `CLAUDE.md` (rules bind you: pre-registration, statistics, gene drops, covariates, long jobs, controlled
access, git), your memory index, and the ledger's part A (sections A1-A3, A7). The label classes (C / R / D / E) of A1
apply to what you register: write down, in each registration, exactly what has already been seen.

## Working rules

- **One amendment per gap**, registered in `paper/docs/registered_experiments.md` and committed before any value of
  its test is computed. Amendment numbers are shared with a parallel session: `grep -n "^## A4[4-9][0-9]"` right before
  you append (A448 was the last one on 2026-11-30, so start at A449 if it is still free).
- **Power stage first**, as in recent amendments (companions and nulls only, no observed statistic); score only if the
  registered gate passes; otherwise report "not decidable" with the power numbers.
- **One scoring run per test**, after a code check on scrambled inputs that computes no observed value.
- Results go to `paper/docs/results_preliminary.md` (header with verdict and blind status, a src comment naming the
  output CSVs). Numbers in text come from those CSVs.
- Jobs over 20 min: `RUN_CAP_GB=30 paper/common/run.sh <script>` detached, with `paper/common/watch_jobs.sh` running;
  budget 20 workers, 100 GB summed caps, at most 6 workers per amendment.
- Use the `clocksync` public API; reuse the scripts named below instead of rewriting them.
- GTEx time of death and protected phenotypes (`data/Gtex_phenotypes/`): aggregates only; never print, write or commit
  per-donor rows.
- Commit each registration and each result with the attribution lines. The push may be blocked by the permission
  check: if so, leave it to the user and say so.

## Gap 1. RIN (and, for age, T2D) balance in the volume contrasts of chronic disease and age

**Why.** CLAUDE.md names RIN as a covariate that can change rhythm strength; it must be balanced, not regressed. The
loudness contrasts behind ledger claims 4.3 and 4.4 (A164, A231, A233, A373 with part 3, A379, A380 / A381, A382) were
matched on cohort, Hardy class, age, sex and ischaemic time, but RIN is in none of their balance tables. A373 also
keeps a T2D imbalance after matching. These claims carry the "metabolic disease and ageing change neither" sentence of
the Summary and the CHIRAL correction.

**Step 1 (descriptive, no registration needed, no clock value).** From the stored matched pairs of each design,
write a balance table: per contrast and cohort, the standardised mean difference of RIN (sample-level, median over a
donor's tissues and per tissue), and of T2D for A373. Flag |SMD| > 0.1. This reads only covariates.

**Step 2 (only where Step 1 flags an imbalance; register first).** Re-run the flagged contrasts matched additionally
on RIN (and T2D for A373), same statistics, companions and equivalence margins as registered originally, and report
pooled against matched values as CLAUDE.md asks. The original values are seen, so the class is R; say so. Decision
rule to fix in the registration: the original verdict stands if the re-matched estimate stays inside the original
equivalence margin; otherwise the claim is restated with the re-matched value.

Scripts: `paper/exploratory/A373_age_loudness/scripts/`, the A379-A382 scripts (`grep -n "Code" ` in their RP entries),
A164 / A231 / A233 (see their entries and `AMENDMENT_INDEX.md`).

## Gap 2. Gene-drop nulls for the core-loop readouts of the oscillator tests and the person volume

**Why.** The oscillator sentence of the Summary ("organs differ mainly in how strongly the body drives them, not in
their own noise") rests on 14-gene values: timed baboon b_t 0.219 (A395) and 0.226 against output companions (A407),
intensive care kappa -0.054 (A412). On the core loop the values are intermediate (b_t 0.295 in A395, 0.460 in A407;
kappa 0.236, 0.054 to 0.468, in A412), and by the CLAUDE.md gene-drop rule the shift is "not decided: precision or the
removed genes" because no drop null was registered. The same holds for the person volume in sheep (A385b: 0.558 on 14
genes, 0.316 core) and mouse (A406: 0.601 / 0.263).

**Test (register first; one amendment covering the five readouts, Holm within it).** For each readout, the A336 form:
all 364 three-gene drops from the 14 genes (or the drops of similar precision as a second null, as A336 defines them),
the statistic recomputed on each 11-gene set with the same design, seeds and bootstraps; report the percentile of the
PER1 / PER2 / NR1D1 drop among all drops and among drops of similar precision, and the paired 14-minus-core
difference with shared bootstraps. Reading fixed in advance, by the CLAUDE.md rule: the trio carries the shift only if
the trio drop sits in the low tail (registered percentile) or the paired difference excludes 0; otherwise "not
decided: precision or the removed genes". Also report the reliability-predicted shrinkage (Spearman-Brown, half-host
leverages) beside each.

The 14-gene and core values are seen (class R for every readout); the drop distributions are not.

Scripts: `paper/exploratory/A395_baboon_timed_gain/scripts/{a395,a407}.py`,
`paper/exploratory/A412_icu_own_noise/scripts/a412.py`, `paper/exploratory/A385_sheep_person/scripts/a385b.py`,
`paper/exploratory/A400_mouse_person/scripts/` (A406), and the drop-null code of A336
(`paper/exploratory/A336_two_readouts/`). Check run times in `paper/results/logs/jobs.tsv`: A412 and A407 run in
minutes, the sheep and mouse designs in hours; 364 drops may need the precision-matched subset or fewer bootstraps for
those two. Fix the subset rule in the registration, not after.

## Gap 3. The psoriatic delay on the core loop in series not used for discovery

**Why.** Ledger claim 4.5 ("psoriatic lesions run about 1 h behind the person's uninvolved skin on the core clock")
rests on A183 (blind cohort GSE154200: core -1.00 h, at the line, q 0.049), on A347 (nine pooled series, core -0.96 h,
q < 0.001, but those series include the archive discovery set A53 / A79) and on A345 (Tsoi pre-mRNA). The archive A54
held-out series (-0.93 h on 14 genes) were never scored on the core loop or against companions, and the A308 rule was
chosen after A183's miss (it was calibrated later, V347).

**First, establish what has been seen.** From the archive (`/home/maxine/Documents/paychere/scCircadianCancer/docs/
RESULTS_preliminary.md`, A53, A54, A79) and the A347 inputs, list every psoriasis lesional / non-lesional series, which
were in the discovery set, which were held out in A54, and which have ever had a core-loop value computed (A347's
per-series output). Report this list to the user before registering: if every held-out series already has a core-loop
value in A347's per-series table, the test is not blind and the gap becomes wording only ("the pooled core-loop value
includes the discovery series").

**Test (if a blind set remains; register first).** Pooled lesional-minus-uninvolved core-loop offset over the series
never scored on the core loop (`clocksync.paired`, as A347), with the V347-calibrated companions (matched, broad and
narrow responsive families on the same swaps), and the 14-minus-core paired difference. Decision rule fixed in
advance: delay p < 0.05 and q beyond the matched family (calibrated). Power stage first with the A347 MDE method; if
the held-out series cannot reach an MDE below about 0.75 h, report "not decidable".

Scripts: `paper/exploratory/A347_inflamed_skin/scripts/{a347,d347}.py`,
`paper/exploratory/A308_psoriasis_calibration/scripts/score_a308.py`.

## Report (at the end of each gap)

For each gap: the amendment, power, verdict, the numbers with their CSV, the class (A1), and the sentence of the ledger
or the Summary it confirms or changes. Do not edit the Summary, the plan or the ledger's part A yourself: propose the
wording change to the user.
