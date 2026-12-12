# What `clocksync.compass` is still missing (2026-12-11)

State after A478, which reran every ported result in paper mode. The positive controls pass and every disagreement has
a named cause, so compass reproduces the paper. Sources:
- A478 `exploratory/A478_full_rerun/QUESTIONS.md` and `output/friction.csv`;
- the disease-scan inventory (`docs/prompts/compass_disease_scan_2026-12-11.md`);
- the clocksync README, tutorial and `to_add.txt`.

Items marked **decision** need the user; the others are fixes that keep the scientific defaults.

**Done (clocksync, 2026-12-11, suggested order 1-3):** 1.1 `power_only=True`; 1.2 `person=` (permutations and
bootstrap by person; stage 5, organ order, timed amplitude skipped; flagged); 2.4 calls on an unbalanced contrast end
in "(unbalanced: <covariate>)"; 3.1 `body.csv` under moments carries `moment_z`, `moment_off_q95`,
`moment_responsive_q95` and the rule that decided it (and `cs.pool` no longer compares a contrast z with a moment
threshold); 3.2 stage 5 prints one scale and drops the empty `person_matched_q95`; 4.1 (diagnosis corrected below);
5.1 README "Design limits" rewritten from A478. Tests in `tests/test_persons_power.py`.

**Decided by the user (2026-12-11), then done (clocksync 814208d, 76f7634):** 2.1 fast mode prints ranks and marks
gene-set words provisional; 2.2 a responsive pool smaller than the clock panel switches to `responsive_broad` (5 of 48
A478 designs: the p23 atlases); 2.3 one seed per organ-order permutation (E6 p 0.0647, was 0.0597; the 56 min were
the gene sets, not the clock's permutations); 2.5 E1 = default run, marked unbalanced, with the caliper companion;
4.2 detection bounds stop early. 1.6 (anchor filter by power) was built, probed on the A478 designs, and withdrawn
on the user's decision: it flagged 97 anchors that carry a detected clock; the A472 pattern rule stays. See A478
QUESTIONS.md.

## 1. Designs compass cannot express yet (found in the disease inventory)

1. **Blind power note.**
   - The problem: detection limits (`mde_<axis>`, "detectable (80 %)") come only from a run that also computes the
     observed contrast. A user who wants to check power before registering must run on scrambled labels, or call
     `clocksync.power` by hand.
   - Proposal: `compass(..., power_only=True)`. It would return per-arm gates, anchors, the balance after matching
     and the detection limits, and no estimate.
2. **Unit is not the person.**
   - The problem: when the unit is a biopsy and several biopsies come from one endoscopy (TAURUS), stage 5 (person
     volume) treats each biopsy as a person. Nothing marks the unit as a sub-person sample.
   - Proposal: a `person=` column, used by stage 5 and the bootstraps (resample persons). Without it, stage 5 is
     skipped when units repeat persons.
3. **One stratum column only.**
   - The problem: endoscopy and gut site, or study and assay, must be pasted into one column by hand. The resulting
     strata may then no longer cross the groups, and the run stops.
   - Proposal: accept a list for `stratum`, combined internally, with a message naming the strata that the groups do
     not cross.
4. **Within-donor state contrasts on single cells.**
   - The problem: `pairs=` compares compartments of one donor, so inflamed vs non-inflamed by cell class needs the
     table rebuilt as `state:class` compartments by hand.
   - Proposal: `pairs_by="inflammation"` would pair each class across the two states within a donor.
   - **Decision:** is this worth an option?
5. **Clock-genes-only tables.**
   - The problem: many registered disease tables hold 14 or 68 genes. Compass flags "off-plane only" but still prints
     calls with the normal words, so a reader cannot tell these calls lack the responsive companions.
   - Proposal: the verdict word carries it, e.g. "louder (off-plane control only)", like item 2.4.
6. **Anchors "these classes where they have >= n donors"** (A478 Q9). The E3 / 5.3b scripts still filter anchors
   themselves, and sparse stroma (IBDverse: stromal in 106 of 359 donors, endothelial in 21) will need the same filter.
   **Decision:** add `anchor_min_donors=`?
7. **Developmental series: a continuous covariate removed within each compartment** (A484, 2026-12-12). Age moves
   every gene in a developmental cohort, so a programme shared by the compartments passes the pattern and gate tests
   (A236); `covariates` balance groups and `stratum` gives intercepts, neither removes a continuous age within a
   compartment. A484 residualised outside compass (`common.development.adjust`, written back at real depths) and fed
   the table in; the faulty A484 check showed the size of the effect (infant inhibitory C 0.76 with age misaligned,
   0.15 removed). **Decision:** add `residualise=[...]` (per-compartment regression of log fractions on donor
   columns before stage 1), with its loss of degrees of freedom stated?

## 2. Statistics and wording (open from A478)

1. **Fast-mode gene-set percentiles are unstable** (Q15). A q95 from 20 sets flips "above gene sets" (PAAD).
   **Decision:** report a rank ("beats 19 of 20") in fast mode, mark the word provisional, or raise the count for the
   pattern stage.
2. **Responsive sets that repeat genes** (Q14). These arise when a tissue has fewer responsive genes than clock genes.
   **Decision:** flag such a family, or switch to `responsive_broad` there.
3. **Organ order vs baseline** (Q21). The clock's permutations run serially on one stream, for 56 min in E6.
   **Decision:** one seed per permutation (parallel; changes the draws).
4. **A call made on an unbalanced design carries no mark** (Q20). E5 htn Aorta "louder" holds at age SMD 0.80 and is
   undecided once balanced. The flag sits only in `flags.csv`. **Decision:** put the imbalance in the word or the
   tier.
5. **How to state E1** with its caliper companion (Q18): **decision** on wording only.
6. **Null of the gate's clock shape** (`to_add.txt`). `p_acrophase` permutes acrophases across genes, but clock genes
   peak at about two phases, so permuted planes often stay clock-like. This makes the test conservative, not
   anticonservative. The gene-set companions now check the gate's specificity, but the acrophase null itself is
   unchanged. **Decision:** keep it, or replace it.

## 3. Outputs that mislead a reader

1. `body.csv` under moments prints z95 thresholds that did not decide the call: E1 is "quieter" at |z| 3.58 against a
   printed responsive_z95 of 4.78 (Q19). Print the moments statistic and its thresholds instead.
2. Stage 5 prints `person_leverage` (fitted) beside the q95 of `person_moment_leverage` (fit-free), which is another
   scale, and an empty `person_matched_q95` column (Q10). Proposal: one line, moment leverage vs the families.
3. The raw D_rho of compass (`estimate_raw` 0.755) is another quantity from the A475 decomposition's raw D_rho (0.555).
   The corrected D_rho is identical. The docstring should define both.

## 4. Speed and memory

1. **Workers copy the inputs** (Q17). GSE151243 was killed at 12 GB with 4 workers and ran with 1. On a laptop this is
   the first failure a user meets. Proposal: memory-map the arrays passed to workers.
   - **Diagnosis (2026-12-11): not the workers.** The script calls `limit_threads(1)` when `--jobs > 1`, which sets
     `OMP_NUM_THREADS=1` before pyarrow is imported; pyarrow then sizes its pool to one thread and reads the
     40 x 56,184 parquet with 13.1 GB instead of 0.82 GB (pyarrow 26). With 4 workers and threads unlimited the whole
     run peaked at 1.9 GB. Fix: `limit_threads` keeps pyarrow's pool >= 4 threads (same file: 0.82 GB). No memory
     map needed.
2. **Detection bounds** could stop a size's replicates once 80 % is reached or excluded (Q11). The bound stays the
   same, but the per-size rates printed would rest on fewer replicates. **Decision.**
3. **Default thread cap of 4** (`config.limit_threads`, `to_add.txt`). It is right for this shared machine and
   arbitrary for a public package. **Decision:** default to all cores, or to a fraction, keeping the environment
   override.

## 5. Release readiness (Phase 8 territory: listed, not started)

1. **README "Design limits" is out of date.**
   - It describes gene-set fits that "fail or collapse", which was the refit control; the default is now moments.
   - It says there is no pooled reading across cohorts, but `cs.pool` now has a pooled gate and a pooled "detached"
     word.
   - Its run times are those of fast mode with refit.
   - Fix: rewrite it from the A478 timings and current behaviour. This is a doc fix, not Phase 8.
2. **The only tutorial (`tutorials/01_quickstart.ipynb`) teaches the old `Dataset` API** (`ds.fit`, `ds.contrast`),
   not `cs.compass`.
3. **Amendment numbers** (A10, A466, ...) appear 214 times in `src/clocksync/*.py` docstrings and messages
   (`to_add.txt`). **Decision:** remove them now, or just before release.
4. **Abbreviated variable names** (`la`, `off`, ...; `to_add.txt`) have not been audited.
5. **Regression tests.** `A478_full_rerun/output/regression_candidates.csv` lists 32 mode-independent rows ready to
   become tests on real data (inputs, value, tolerance). None is in the suite yet; the suite has 207 tests on
   synthetic data.
6. **Reference choice in disease-only designs** (`to_add.txt`). With no healthy arm, the choice of anchors rests on the
   learned rule alone. **Decision:** turn the brain-style anchor check (A141) into a general test.
7. **Uncommitted files of another session** in clocksync: `.gitignore`, `pyproject.toml`, `tests/test_additions.py`,
   `src/clocksync/utils.py`, `tests/__init__.py`. They need an owner before release.
8. **Backups.** The last pushes were refused by the permission classifier. clocksync `main` (3fbac58) and the analysis
   repo (fca8236 and later) must be pushed by the user.

## Suggested order

1. **Before the disease scan runs:** items 1.1 (power-only) and 1.2 (person unit). The scan needs both, and its prompt
   currently works around them.
2. **Then:** 3.1, 3.2 and 2.4, so the printed words match what decided them.
3. **Then:** 4.1 (memory) and the README rewrite (5.1).
4. Everything marked **decision** goes to the user. Tutorials, naming and the remaining release items wait for
   Phase 8.
