# Prompt: full rerun of the ported results on the current compass (paper mode), 2026-12-10

Read `CLAUDE.md` first and follow it throughout: pre-registration, numbers only from output files, GTEx controlled
access, long jobs through `run.sh`, the worker budget, and never `pgrep`/`pkill` by pattern.

## Context

Over 2026-12-07 to 12-10 the paper's results were ported to `clocksync.compass` and checked:
- A470 (`exploratory/A470_compass_port_check/`) ported the summary slide and positive controls;
- A475 (`exploratory/A475_compass_port_followup/`) closed the disagreements and ported the remaining ledger rows;
- A476 / A477 rebuilt parts of the pipeline.

The A470/A475 numbers were produced in **fast mode** with the **old gene-set control** (a host refitted on random gene
sets). They are now out of date. The pipeline is ready, and every earlier ported result must be rerun once on the
current code in **paper mode**, the mode whose results will be reported.

What changed since A475 (details in `docs/results_preliminary.md`, A476 onwards; clocksync commits d6746b8 to 8530ac3):

1. **Stage-4 gene-set control:** `gene_set_stat="moments"` (A476 K11) is the default. There is no host fit on gene
   sets: the clock is compared with 40 off-plane planes of the clock genes and 20 responsive gene sets.
   - Volume and offset: two-sided |z| rule, plus a check that a volume change is carried by the target-host
     covariance.
   - Own noise: compared with the families' change of total target variance.
   - Coupling: specific when its driver (volume or own noise) is.
   - Body-wide rows are no longer blanked by one failed gene set.
2. **Exposure route:** uses the same control on exposure-weighted moments.
3. **Hospital-hours sampling:**
   - Stage 5 (person volume) reads the clock plane centred on a circle fit. The old mean-centred leverage fired on the
     window alone; windows under 8 h are descriptive.
   - Per-donor host phases and amplitudes use a geometric circle centre when reliable (>= 3 anchors, window >= 8 h),
     with `phase_sd_h` / `amplitude_sd`.
4. **Matching:**
   - Deterministic: ties were broken by string-hash order, so matched donors changed between runs.
   - Balance after matching is recorded in `settings["balance"]` and flagged above SMD 0.1.
   - `match_caliper` is optional. The E5 designs were found unbalanced on age (SMD 0.80) after matching.
5. **Outputs:**
   - Multiple-testing note in the summary, with `alpha_<axis>` columns.
   - Organ-order score: D_rho raw and corrected, with reliabilities.
   - Paired `r` renamed `log_var_ratio`.
   - Clearer two-anchor message.
6. **Pooling (`cs.pool`):**
   - Set-wise gene-set threshold for the gate.
   - Optional random-effects pooled reading with a pooled "detached" word.
   - Pools runs saved to disk (`Compass.load`, `to_dir` now writes `settings.json` and `shared_gene_sets.csv`).
7. **Inputs:** `io.read_wide` reads wide parquet/csv in column chunks; `from_bulk` and `read_pseudobulk` use it for
   file paths.

## Task

### 1. Inventory (no compass statistic computed)
List every run of A470 and A475 with its script, design, inputs and old value:
- A470: `scripts/report.py` and the run functions in `scripts/e_gtex.py`, `e_cells.py`, `c_mouse.py`;
- A475: `output/report.csv`, `output/regression_candidates.csv` (22 rows), `scripts/p_*.py`.

Include C1-C4, E1-E6 (E5: all seven conditions), age, organs (2.1 / 3.1 / 2.4), the lesion series (1.2, 1.4, 4.6),
fetal adrenal (6.1), tumour fibroblast (5.1), stroma pool (5.2), cancer classes (5.3b) and type offsets (2.3).
Estimate paper-mode runtimes by profiling one GTEx design and one atlas design first; paper mode has more
permutations and gene sets than fast mode.

### 2. Register an amendment before running
Next free number (A478 or later) in `docs/registered_experiments.md`, committed before any run.
- It is a consistency check, **not a new claim**. **NOT BLIND** to every A470/A475 value.
- Fix, per row, what counts as agreement with the A475 value: the A475 tolerances in `regression_candidates.csv`; for
  calls, the same verdict word.
- Fix the positive controls that must hold:
  - E1: body shared rhythm "quieter";
  - C1: liver "less coupled";
  - C3: tissue amplitude/offset agreement with the A123 truth, r >= 0.9.
- Fix the rule for unbalanced designs. After matching, any covariate above SMD 0.1 is rerun with `match_caliper=0.2`,
  and both estimates are reported (CLAUDE.md covariate rule).
- Fix the decision: a failed positive control stops the rerun, and that row goes to the user before anything else.

### 3. Run
- Every row through the public API (`cs.compass`, `cs.pool`), `mode="paper"`, seed 0.
- Reuse the A470/A475 loaders and designs unchanged except for the mode and the new defaults. Write to a new
  amendment folder `exploratory/A47x_full_rerun/output/<row>/` with `to_dir`.
- At most 16 workers in total and about 120 GB summed `RUN_CAP_GB`. Use lanes of 4 through
  `RUN_CAP_GB=.. paper/common/run.sh`, detached, with `paper/common/watch_jobs.sh 60` running in the background.
- Save every run with `to_dir`, so later pooling (5.2, E3, cancer classes) can use `cs.pool(folders)`.

### 4. Trace the divide-by-zero warning
A RuntimeWarning (divide by zero) printed in every A475 organ run (`stages.py`, around line 421 at the time). It does
not reproduce on simulated data.
- Run one organ design with `-W error::RuntimeWarning` to find the line.
- Fix it in clocksync with a test if it can change a value; otherwise silence it locally with a comment.

### 5. Report
- `output/report.csv`: one row per run, with the old value (A475, fast, refit), the new value (paper, moments), agree
  yes/no, and a cause for every disagreement: the gene-set control, paper mode, matching, hospital-hours centring,
  stage 5, or a real change.
- An entry in `docs/results_preliminary.md` with the numbers from `report.csv`.
- Update `regression_candidates.csv` to the paper-mode values; propose regression tests (inputs, expected value,
  tolerance) for the rows that agree.
- A friction log (as A475 `output/friction.csv`) for anything a new user would stumble on.

## Rules specific to this task

- **GTEx:** phenotypes and times of death stay in memory. Commit only aggregates. Filter "GTEX-" from anything printed
  from logs. Stage-R folders stay git-ignored.
- **Code:** do not change scientific defaults (gate, anchor rule, test tiers, thresholds, K11 rules) without asking the
  user. Bug fixes in clocksync are fine, each with a test, the full suite run, and a commit with the attribution line,
  pushed.
- **Other session's files:** never touch the uncommitted clocksync files of another session: `.gitignore`,
  `pyproject.toml`, `tests/test_additions.py`, `src/clocksync/utils.py`, `tests/__init__.py`. Run the suite with
  `--ignore=tests/test_additions.py`.
- **Process control:** wait on explicit PIDs, `jobs.tsv` lines or output files; kill only by explicit PID.
- **Scope:** do not start Phase 8 (naming, tutorials, figures).
- **Ask the user first** for anything outward-facing, and before changing a registered decision.
- **Subagents:** may run clearly bounded lanes. Verify their numbers against the output files before they enter the
  docs.

## Pointers

- **Current pipeline:** `clocksync/src/clocksync/compass.py`, `moments.py`, `pool.py`, `stages.py`, `io.py`.
- **What each change did and why:** `docs/results_preliminary.md`, A475 to the end.
- **Background:**
  - `docs/COMPASS_PORT_PLAN_2026-12-05.md`, the claims compass must reproduce;
  - `docs/PAPER_BUILD_2026-11-30.md`, the ledger rows;
  - `docs/prompts/compass_port_check_2026-12-07.md` and `compass_port_followup_2026-12-08.md`, the two earlier ports.
