# Prompt: compass port follow-up (2026-12-08)

You continue the compass port check (A470). The purpose is to **improve the pipeline**: easier to use,
more resilient, scientifically accurate. You are not porting the paper's results for publication. The user will port
them by themselves once the pipeline is ready. No result you produce here is a paper claim.

## Read first
- `CLAUDE.md` (rules, machine budget, long jobs, GTEx controlled access, git).
- A470: registration in `paper/docs/registered_experiments.md` (search "## A470"), results in
  `paper/docs/results_preliminary.md` (search "## A470"), the original prompt
  `paper/docs/prompts/compass_port_check_2026-12-07.md`, and `paper/exploratory/A470_compass_port_check/`
  (`scripts/`, `output/report.csv`, `output/friction.csv` (20 friction points), `output/timing.csv`).
- The results ledger: `paper/docs/PAPER_BUILD_2026-11-30.md`.
- Anchors changed after A470 (A473, A474): `clocksync/docs/anchors.md`, `clocksync/CHANGELOG.md`.
  - `anchors="auto"` is now exclusion outside the CNS, and microglia and glia in it.
  - `cs.Dataset(anchors="auto")` follows the same rule; `"paper"` keeps the old fixed rule.
  - GTEx brain tissues, blood and pituitary are excluded as anchors. So friction point "C3 anchors picks basal ganglia"
    should be gone: confirm it by rerunning C3, and compare log2 amplitude r with A123 (0.976 old; 0.869 in A470).

## Tasks, in order
1. **Register first.** Add A475 to `registered_experiments.md` before any scoring: an extension of A470 with the
   same status ("consistency check, NOT BLIND, not a new claim"). List what is rerun, what is newly ported, and what
   counts as agreement (the A470 rules for rerun items, and an equivalent rule set per newly ported item, written
   before running it). Commit and push.
2. **Explain the A470 disagreements.** For each one, find the cause and propose the pipeline change. Implement the
   change only when it is a bug fix or a missing check; ask the user first when it changes what a result means.
   - **E1 timed run:** the timed body amplitude reads about 36-fold lower, which is implausible. Ventilated donors'
     times of death no longer line up with their clock (A314), and compass does not check that. Does compass need a
     check that recorded times track the host before it uses them, and what should it print when they do not?
   - **E3 "detached" per cancer** (1 of 8 cancers; the old result was pooled): is this power, the rule (pattern AND
     coupling bound < 0.30), or a missing pooled reading? Quantify each cancer's detection limit. Propose either a
     pooled reading or wording that says "not decided" when the bound cannot reach 0.30.
   - **E6 brain death:** D_rho 0.81 vs 0.621 (p 0.059). Find out where the difference comes from (anchors, gene set,
     donors, test).
   - **E5 obesity "reordered"** (p 0.0196; A379 found no reorder; outside the registered criteria): triage it.
     Check the multiplicity, the gene-set companions, the reference phase spread (CLAUDE.md pair-phase rule), and
     whether the call survives the A474 anchors.
   - **C1 companions:** with two anchors, neither is read. Decide what compass should say or do.
3. **Work through `friction.csv`.**
   - Fix the bugs and the missing checks in clocksync, each with a test. For example:
     - a stratum column used silently, with no check that it equals the groups;
     - anchor-count checks up front (one anchor: stop with a clear message);
     - a failed gene-set fit that makes thresholds infinite while the verdict says "steady" (this must not happen);
     - per-compartment contrasts with no intervals.
   - Document the design limits in the user docs.
   - Runtime: GTEx takes 25-64 min in fast mode, against the README's 11 min. Profile it and fix the cause, or
     correct the README.
   - Add a `status` column to `friction.csv` (fixed + commit / documented / open + why).
4. **Run what was not run:** E5 for hypertension, IHD, COPD, depression and smoking (about 30 min of GTEx each).
5. **Port the remaining results.** List the `PAPER_BUILD_2026-11-30.md` rows that A470 did not cover. Port each one
   by calling compass as a new user would: public API, one call, the defaults unless the design needs otherwise.
   Record:
   - the friction you hit;
   - whether compass gives the old call;
   - for every disagreement, whether the cause is the pipeline, the old analysis, or power.

   Each ported result whose agreement is clear becomes a candidate **real-data regression test**. Record the inputs,
   the call and the tolerance in a table, so that a later agent can turn them into tests.

## Rules for this work
- Do not change scientific defaults (anchor rule, thresholds, the gate, tiering of tests) without asking the user.
  A failed port is reported, not tuned away.
- Every number in the docs comes from an output file. GTEx: aggregates only. Never print or commit per-donor rows,
  phases or times.
- Long runs go through `RUN_CAP_GB=.. paper/common/run.sh`, detached, with `watch_jobs.sh` running. At most 6
  workers for this amendment.
- Commit with the attribution lines and push `main` in both repos after every commit. Never touch other agents'
  uncommitted files in `clocksync/` (`.gitignore`, `pyproject.toml`, `tests/test_additions.py`,
  `src/clocksync/utils.py`, `tests/__init__.py`).
- Do not start Phase 8 (naming, tutorials, figures).

## Deliverables
- A475 scored in `results_preliminary.md`: a table per item (old, compass, agrees, cause).
- clocksync commits with tests.
- `friction.csv` with status.
- The regression-test candidate table.
- A short list of the decisions that need the user.
