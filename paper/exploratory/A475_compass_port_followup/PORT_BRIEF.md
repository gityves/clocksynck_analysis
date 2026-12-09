# A475 Part 2 port brief (for the port agents)

Read first: `CLAUDE.md` (rules, long jobs, git), the A475 registration (`paper/docs/registered_experiments.md`, search
"## A475"; Part 2 table = your agreement rules, fixed before running: do not change them), A470's scripts
(`paper/exploratory/A470_compass_port_check/scripts/`, especially `_inputs.py` and `e_cells.py`) for how compass was
called there, and `clocksync/src/clocksync/compass.py` docstring of `compass()`.

**Use compass as a new user would.** One `cs.compass(...)` call per design, public API, `mode="fast"`, `seed=0`,
defaults unless the old design needs an option. Your worker budget is given in your task (`n_jobs`); do not exceed it.
Runs longer than ~5 min go through `RUN_CAP_GB=<gb> paper/common/run.sh <script> [args]`, detached (`setsid nohup ...
> /dev/null 2>&1 &`), checked with `paper/common/jobs.sh`. Never infer success from a process list.

**Do not modify clocksync.** If compass crashes, gives an unclear message, lacks an option or seems wrong, log it as
friction and tell the lead in your final report (with the traceback / evidence); do not work around it silently. A
workaround in your script is allowed only if logged as friction.

**Files** (folder `paper/exploratory/A475_compass_port_followup/`):
- scripts: `scripts/p_<topic>.py` (one per data source; docstring with usage), sharing a `run(name, data, **kw)` like
  `p_gtex.py` (outputs in `output/<name>/`, wall time in `output/timing.csv`);
- `output/report_<agent>.csv`: one row per registered readout: row (ledger), readout, old (from the old output file;
  give the file in `note`), compass, lo, hi, interval (what kind), call (compass's words), agrees (yes / no / not
  testable), cause (for a "no": pipeline / old analysis / power / design, with the evidence), note;
- `output/friction_new_<agent>.csv`: example, stage, kind (error / unclear message / missing option / missing output /
  slow stage / design limit / confusing output), note;
- `output/regression_<agent>.csv` for every row that agrees: row, inputs (paths + loader + filters), call (the exact
  compass arguments), readout (column of which compass table), expected (value), tolerance (the registered rule).
Every number in these files is read from compass output files, never typed from memory.

**Triage of a disagreement** (A470 order): (1) inputs or design differ from the old run (donors, compartments,
anchors, gene set 14 vs core, strata, matching): reproduce the old design inside compass first; (2) an intentional
compass change (A464-A469, A474 anchors: see `results_preliminary.md` A470 section); (3) neither: the cause stays
open and is reported. A failed port is reported, not tuned away; do not try other settings until it agrees.

Final report (<= 600 words): per row old / compass / agrees / cause, friction found, anything that needs the lead.
