# A464 calibration harness: brief for script-writing agents (2026-12-07)

Goal: write the stage-B calibration scripts of amendment A464 (read it: `paper/docs/registered_experiments.md`,
section "## A464", the hypotheses H464.1-H464.6 with their pass rules). Synthetic data only. You write scripts and run
**smoke tests only** (1-2 cohorts per cell, reduced permutations) to check they run and to time one cohort per cell.
Do not launch the full runs: the lead does, through `paper/common/run.sh`.

## Rules
- Python: `$(conda info --base)/envs/sccc/bin/python`. clocksync is installed editable from `clocksync/src`.
- Do NOT edit anything under `clocksync/` or `paper/exploratory/compass_2026-12-03/`. If a compass function is
  missing or broken, say so in your report instead of patching it.
- Scripts go in `paper/exploratory/A464_compass_audit_fixes/scripts/h464_<n>_<name>.py`, outputs in
  `paper/exploratory/A464_compass_audit_fixes/output/h464_<n>/` (`draws.csv` one row per cohort x reading, `rates.csv`
  the per-cell summary that the pass rule reads, plus `summary.txt` stating each pass rule and whether it holds).
- Style: like the audit scripts (`paper/exploratory/compass_2026-12-03/audit/check_*.py`): module docstring with design,
  scenarios and the command line; argparse with `--reps`, `--jobs`, `--perm` (and `--smoke`); joblib `Parallel` over
  cohorts; each worker calls `clocksync.config.limit_threads(1)`; `warnings` silenced inside workers. Print one flushed
  progress line per finished cohort (`print(..., flush=True)`), so that a log silent for > 15 min means stuck. Write
  `draws.csv` incrementally or at the end (your choice, but a crash must not lose all finished cohorts: write partial
  results every ~20 cohorts).
- Builders: import from `paper/exploratory/compass_2026-12-03/audit/common.py` (`arms`, `genome`, `ANCHORS`, `WF`,
  `ORGANS5`) by adding that directory to `sys.path`. `arms(base, change, n, windows, seed, tau, depth, labels, n_genes,
  with_genome)`: `tau` is the gene-level noise SD of the clock genes (simulate) and, when != 0.05, of the non-clock genes.
  **Gene noise 0.35 for clock and non-clock genes unless the hypothesis says otherwise** (`tau=0.35`).
- compass internals to call (module: `C = importlib.import_module("clocksync.compass")`):
  - `C._contrast(ds, lab, levels, targets, controls, n_perm, n_boot, seed)` -> `Contrast` (aligned permutations, arm
    prior, host gate per arm; `c.observed is None` when an arm gate failed).
  - `C._classify(c, [], C.MARGINS, levels, sets_q95_or_None, sets_needed_bool, set())` -> per-compartment table with
    `call_<axis>` in ("up", "down", "undecided", "equivalent", ...), `p_<axis>_adj` (BH over compartments x axes).
  - `C._anchor_guard(c, ds, table, dtab, lab, levels, targets, controls, st, seed)` with `st = dict(perm=..., boot=...)`
    -> dict(called, dropped, verdict, contrast (kept reading or None), dataset).
  - `C._body_stats(c, ks, welch=False|True)` -> {"shared rhythm"|"own noise"|"coupling (d*)"|"offsets (joint)":
    dict(estimate, draws, sd, z, p, ...)}; `welch=True` needs the contrast run with `n_boot > 0`.
  - `C._coverage_match(host, lab, levels, min_donors)` -> (matched labels or None, info) with `host =
    ds.fit(n_boot=0, gate=False).host`.
  - `C._order_vs_baseline(t, WF, {}, lab, levels, baseline, dict(rho_perm=..., gene_set_perm=0), seed, False)` -> dict
    with estimate (disattenuated D_rho), p, rho_first, rho_second, baseline_reliability, baseline_reliability_lo.
  - `C._reliability_bound(z, pb, donors, n_halvings, rng)` with `z = clocksync.pairwise.states(t, WF)`.
  - `G.holm`, `G.bh` from `clocksync.stages`.
  - Module switches you may set per reading inside a worker: `C.SPREAD_ROBUST`, `C.PER_ARM_WEIGHTS`, `C.REL_MIN`.
- Dataset: `clocksync.dataset.Dataset(table, anchors=[...], donors=donors_df, weight_by=None|label_series)`.
- Budget for smoke tests: at most 4 worker processes, a few minutes. Report the wall time of one cohort per cell
  (with the full-run permutation counts if you can measure it; otherwise extrapolate and say so).

## Report (short)
Script path(s), what each cell simulates, the command line for the full run, measured or extrapolated time per cohort
and for the full run on N workers, smoke-test output (a few numbers, labelled "smoke, not results"), and anything in
compass that looked wrong.
