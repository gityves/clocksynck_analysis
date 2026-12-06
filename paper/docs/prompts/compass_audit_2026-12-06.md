# Independent audit of the `compass` pipeline: scientific accuracy and code quality (2026-12-06)

You are an independent reviewer of `clocksync.compass`, the one-call pipeline of the method `clocksync` (untimed,
host-referenced circadian inference from clock-gene pseudobulks; Naef lab, EPFL). You did not write it. Your job is to
find what is wrong, missing or more complicated than it needs to be, and to propose improvements ranked by importance.
Do not trust the docs, the docstrings or the concerns listed below: check every statement against the code, and where
the code cannot settle it, against a small synthetic check.

## Read first
- `CLAUDE.md` (project rules: pre-registration, statistics rules, gene-drop rule, pair-phase rule, covariate rule,
  compute budget, controlled-access data). They apply to you.
- `paper/docs/METHOD.md` (the method), `clocksync/README.md` (the user-facing description of compass),
  `clocksync/CHANGELOG.md` (what changed and why).
- `paper/docs/COMPASS_PIPELINE_2026-12-03.md` (design memo, calibration results, known limits) and
  `paper/docs/COMPASS_PORT_PLAN_2026-12-05.md` (what was ported from the paper's analyses and what is open).
- `paper/docs/prompts/handoff_gene_noise_compass_2026-12-05.md` (gene-level noise findings, A463).
- Code: `clocksync/src/clocksync/compass.py` (about 2,000 lines; the entry point `compass()` and its stage helpers),
  `stages.py`, `power.py`, `dataset.py` (`Dataset.contrast`, `gate`, `shared_time`, `fit`, `covariate`),
  `_core/shared.py`, `_core/plane.py`, `_core/host.py`, `paired.py`, `pool.py`, `repeated.py`, and the tests in
  `clocksync/tests/` (`test_compass.py` holds the end-to-end runs and the synthetic cohorts `_cohort`, `_arms`,
  `_genome`).
- Calibration scripts: `paper/exploratory/compass_2026-12-03/scripts/` (`reorganization_rule.py`, `mde_check.py`,
  `gene_set_rule.py`, `permutation_shift.py`) and their outputs in `../output/`.

## Part 1. Scientific accuracy

1. **Null and wording, statistic by statistic.** For every verdict compass can print (stage 1 "clock-shaped" and
   "not detected"; stage 2 gate pass and fail; stage 3 "shares the host's time beyond gene sets" and its alternatives,
   the contamination verdicts; stage 4 "detached", "more coupled", "quieter", "louder", "noisier", "steadier",
   "shifted", "steady (within margins)", "undecided", "moves with gene sets"; over the compartments "quieter",
   "noisier", "detached", "reorganized"; organ order "reordered", "not applicable"; exposure trends; paired r and
   offset; person volume; known times), write down:
   - the null hypothesis the test actually encodes (what is permuted, what is held fixed, which estimator, which
     standardisation, which gene-set comparison and multiple-testing tier);
   - the alternatives it is sensitive to, and the non-clock or design effects that would also reject it;
   - whether the printed words claim more than that (e.g. "detached" for a coupling drop that could come from a
     change in host spread, sampling window, amplitude, gene noise or composition).
   Give a table: verdict | null | rejected also by | wording OK / overclaims / underclaims | suggested wording or
   extra guard.
2. **Coverage of the nulls by the gene-set companions.** What do the matched and responsive families rule out (a
   donor-level non-clock programme shared by compartments, stress / glucocorticoid response), and what not (e.g. a
   programme that is itself rhythmic, composition shifts, ambient RNA)? Is the "above the 95th percentile of both
   families" rule calibrated in each place it is used, or only where it was simulated?
3. **Missing tests.** Which claims compass makes, or a user would draw from its summary, have no test or no
   companion? Which design channels (unequal sampling windows between arms, unequal donor numbers, depth, RIN /
   ischaemic time, death type, cohort, cell composition) can produce a call, and is each one guarded, flagged or
   ignored? Check that the covariate rule of `CLAUDE.md` (balance, do not just regress) is what the code does.
4. **Coverage of internal desynchrony.** The paper treats desynchrony as an umbrella with several manifestations
   (loss of coupling, loss of amplitude, more own noise, phase shift of one organ, loss of organ order or
   reorganization, loss of a shared time, a state that is a line rather than a clock, person-level amplitude
   differences). List the manifestations of internal desynchrony that are biologically plausible (including ones not
   implemented, e.g. mistiming of single genes within a compartment, change of the clock's shape, bimodal or
   mixed-phase populations, cell-level desynchrony within a compartment, period changes) and, for each: detectable
   from untimed donor x compartment pseudobulks or not, covered by compass or not, and what it would take to add.
5. **Calibration status.** For each test: calibrated by simulation (where, with what result), unit-tested only, or
   untested. Point out where the simulations used an unrealistic noise model (gene-level noise SD 0.05 vs about 0.35
   in GTEx) or a design far from real data.

## Part 2. Code quality

1. **Readability:** structure of `compass.py` (one module of about 2,000 lines with many private helpers), naming,
   comment density, whether a new user can follow a stage from the docstring to the code.
2. **Documentation of `compass()`:** does the docstring tell a user what each parameter does, what each output
   table and column means, and how to read a negative result, with minimal reading time? What is missing or wrong?
3. **Unnecessary code:** dead branches, duplicated logic (the gene-set loops in stages 2, 3, 4, exposure,
   arrangement, D_rho, person volume follow similar patterns), parameters nobody can reach, leftovers of earlier
   designs.
4. **Simplest approach:** where a simpler estimator, test or data flow gives the same answer.
5. **Resources:** profile a fast-mode and a paper-mode run on a synthetic cohort of realistic size (about 30
   compartments x 150 donors with 1,500 non-clock genes; build it with `clocksync.simulate.simulate` and `_genome`
   from the tests). Report CPU time and peak memory per stage, what dominates (gene-set re-reads, permutations,
   bootstraps, refits of the host, re-projection of whole tables when one compartment changes), and concrete ways to
   cut them (caching projections, sharing permutations across sets, vectorising, fewer refits) with an estimate of
   the gain. Check that `n_jobs` is honoured everywhere it should be.

## Part 3. Deliverable
Write `paper/docs/reviews/COMPASS_AUDIT_2026-12-06.md`:
- a one-page summary: the five most important findings;
- Part 1 tables and findings; Part 2 findings with `file:line` references;
- a ranked list of improvements: what, why (the finding), expected effect, cost (hours of work, compute), and whether
  it needs a registered amendment (anything that re-scores a paper result does);
- every number taken from an output file or from a check you ran (give the command and the output path); label any
  statement you could not verify as unverified.

## Rules for this audit
- Read and test; do not modify `clocksync/` or the paper scripts. Throwaway scripts go in
  `paper/exploratory/compass_2026-12-03/audit/` (create it); outputs in `audit/output/`.
- Synthetic data only, unless a check needs real data; then use processed data under `$SCCC_DATA` read-only, and for
  GTEx report aggregates only (time of death and protected phenotypes are controlled access: never print or write
  per-donor rows).
- Compute: at most 8 workers and 40 GB in total (other jobs share the machine). Anything longer than 20 min runs
  through `RUN_CAP_GB=<gb> paper/common/run.sh <script.py> [args]`, detached, and is checked with
  `paper/common/jobs.sh`.
- Python: `$(conda info --base)/envs/sccc/bin/python`; call `clocksync.config.limit_threads()` in your scripts.
- Do not commit; leave the report and the audit folder for the user to review.

## Concerns of the author (2026-12-06). Check them; do not take them as findings.
Output paths below are relative to `paper/exploratory/compass_2026-12-03/`.
1. **Joint reorganization verdict ("offsets (joint)") has little power under real gene noise.** Calibrated (0-0.067
   false calls without reorganization) but a 1 h scatter of organ offsets is found in 0.233 of simulated cohorts at
   gene-noise SD 0.35, against 0.900 at 0.05 (`output/reorganization_rule_aligned_tau0.35/rates.csv`). Is there a
   more powerful statistic, or is the limit intrinsic to untimed data?
2. **D_rho (organ order against a baseline group) was never simulated under realistic gene noise.** It carries the
   paper's brain-death claim (compass reproduces D_rho 0.608 vs 0.621 in A317). Its calibration and power under gene
   noise are unknown; the new between-arm arrangement (pair phases, `_arrangement`) has unit tests only.
3. **Coupling c is attenuated by gene-level noise** (about 40 % of psi in GTEx is gene noise); `coupling_bracket`
   (`extra_poisson="estimate"`) over-corrects; `gene_noise_share` is an upper bound. Are the stage-3 wording and the
   d* contrasts honest about this? Group contrasts were judged unaffected because both arms carry the same share:
   is that true when the arms differ in depth, cell numbers or disease-driven non-clock variation?
4. **Detection limits** (`_mde`, `_refine_mde`): refined per compartment by planting the limit, power at the limit
   0.725-0.925 in `output/mde_check/rates.csv`, still about one SE under 0.8 for coupling and offset. The limits of
   the statistics over the compartments, exposure trends and the paired offset are analytic only (the permutation null
   widens under a true change, so these are likely optimistic). The exploratory tier's limit uses the unadjusted
   level although calls use Benjamini-Hochberg (optimistic); the body limit uses Holm's first step (conservative).
5. **Wording of per-compartment axes.** "shifted" is an offset relative to the compartments' mean (reference-free):
   one organ moving shifts the mean and so every other offset a little. "quieter" (log z2 ratio) is amplitude
   relative to the host, while the body-wide "quieter" is the shared rhythm S = z2 V including host spread. "steady"
   rests on fixed equivalence margins (d* 0.10, amplitude 0.8-1.25, offset 1 h): are they justified?
6. **Real-shape null** (`stages.shape_null`): maps the arms' host-spread ratio entirely to a narrower sampling window
   (an assumption), draws a random GTEx peripheral profile per compartment, does not read the gene sets, is off in
   fast mode and has no calibration of its own.
7. **Contamination check** (`stages.ambient_upper`, `contamination_reach`): tested on synthetic data only; the bound
   needs genes the compartment does not express (genome-wide counts); the reach uses only the pairing z of the shared
   time, not coupling or amplitude.
8. **Failed gene-set fits count as reaching the clock (+inf).** Conservative by design; could it make a whole family
   unreadable in some designs (more than 5 % failures puts the 95th percentile at +inf and blocks every call)?
9. **Stage-3 shared time (`Dataset.shared_time`) and the older `Dataset.gate(targets=)`** use different
   permutations (the older one ignores strata; kept for published scripts). Is compass consistent?
10. **Organ-order rule:** the reference's pair-phase spread chooses the test (below 1 h only the joint distance
    applies). The 1 h threshold comes from the pair-phase rule (A371), not from a simulation of these statistics.
11. **Code:** `compass.py` grew by accretion over three days; the gene-set loops are near-duplicates; warnings are
    silenced broadly (`warnings.simplefilter("ignore")`), which may hide real problems; every planted or simulated
    replicate rebuilds a `Dataset` and re-projects the whole table; paper mode is slow on large atlases, mostly
    because of the gene-set re-reads; one end-to-end test group takes about 12 minutes.
