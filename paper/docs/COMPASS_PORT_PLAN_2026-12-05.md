# What compass needs to reproduce the paper (2026-12-05)

**Status.** A planning list (user, 2026-12-05: "list what is missing to reproduce the results of the paper and should be
incorporated in the pipeline"). No analysis was run. Claims are the ledger's A2 rows (`PAPER_BUILD_2026-11-30.md`), in
the figure plan of `COMPASS_STRUCTURE_2026-12-01.md`. "Compass now" refers to `cs.compass` as of clocksync f22a1fc
(memo `COMPASS_PIPELINE_2026-12-03.md`).

## Scope (user, 2026-12-05)
Compass is a simple, coherent pipeline for future users: it detects the kinds of effects the paper reports, with
minimal code and little to learn. An addition enters compass only if a user with similar data would want that
verdict; it runs by default from the design (no new option where the data can decide), and it reports its result and
its limit in the summary. Analyses that only the paper needs stay as paper scripts calling compass and `Dataset`.

| enters compass | stays a paper script |
|---|---|
| A1 core loop beside 14 genes (automatic) | rho across organs and species (3.1) |
| A2 body-wide verdicts: volume (Q*), drive vs own noise (kappa), reorganization (D_rho / joint distance), offset spread ("one time") | difference of two r's, twin pairs (1.2) |
| A3 reference group, continuous exposures | psoriasis minus atopic as such (a contrast of two pooled runs, A6) |
| A4 as the engine of anchor-free pair phases (not a user option) | output-gene rhythms (A11; stays in `Dataset.gene_rhythms`) |
| A5 sample-level covariates | orderer benchmark, outcome models, PER1, oscillator frame, pre-mRNA, dispersion |
| A6 `cs.pool` over runs | |
| A7 detection limits for every verdict | |
| A8 `times=` validation when sample times are known | |
| A9 repeated samples of a person (a design, like `pairs`) | |
| A10 person volume (stage 5) | |
| A12 single-compartment dimensionality (stage 1) | |
| A13 paired route: offset against gene sets, limits | |

## The main gap
Compass reads and calls **one compartment at a time**. Most systemic claims of the paper are **statistics over the
compartments**, each compared with the same statistic on the gene sets:

| statistic | claim | definition (registration) |
|---|---|---|
| Q* | 4.1 | median over tissues of the log ratio of the debiased clock-plane variance, minus the matched sets' median (A315) |
| kappa | 3.3 | median companion-excess d psi over median d S across tissues (A412) |
| D_rho | 4.2 | agreement of the pair-phase order with a reference group (fast deaths), post-mortem minus organ donors (A317) |
| rho | 3.1 | Spearman of own amplitude and coupling across tissues (A383, A394) |
| spread, R | 2.3 | circular SD of cell-type offsets within an organ; within-organ Spearman of gain on offset (A437) |
| leverage | 2.4 | correlation of the person's radius between split hosts (A336, `clocksync.elasticity`) |

## Additions (each unlocks several claims)

| id | addition | claims | existing code | size |
|---|---|---|---|---|
| A1 | **Two readouts at every stage**: 14 genes and core loop side by side (A336 convention), or any declared gene subset (the fetal "signal layer"); the core loop as primary when registered so (psoriasis) | 2.4, 3.3, 4.2, 4.5, 6.1, 6.2 | waveform subsets; `paired.cohort_states(drop_genes=)` | S |
| A2 | **Statistics over the compartments**, read on the clock and on every gene set, with label permutations and donor bootstraps: median ratios and their companion excess, slopes (kappa), relations (rho, R), offset spread, D_rho, the joint reorganization distance being calibrated | 2.3, 3.1, 3.3, 4.1, 4.2 | none generic (per-amendment scripts) | M |
| A3 | **Group designs beyond two arms**: a reference group (fast deaths for the ICU and brain-death contrasts), stages 1-2 per arm against the gene sets (A317 H317.2 excess C), ordered or continuous exposures (ventilation time, age) | 3.3, 4.1, 4.2, 4.4 | `Dataset.covariate` | M |
| A4 | **Anchor-free pairwise layer**: pair r and pair phases between compartments of the same donors, placebo-calibrated p (A283) | 1.4, 2.2, 4.2 | `clocksync.pairwise` | M |
| A5 | **Sample-level covariates** (RIN, ischaemic time, composition): compass takes donor columns only, but these vary between a donor's tissues; adjust and balance them | 2.1, 4.2 (A318), 4.3 and 4.4 (ledger gap 1), 6.1 | none | M |
| A6 | **Pooling over runs** (`cs.pool`): matrix per cohort / cancer / atlas, pooled estimates, I^2, number of runs beyond the gene sets (user, 2026-12-03: pooling rather than cross-dataset contrasts) | 2.2, 2.3, 5.0-5.3b | per-amendment scripts | M |
| A7 | **Detection limits at the design** for every stage-4 axis, every A2 statistic and the paired offset (MDE by simulation), so every null comes with what it could have seen | 2.2 (A326), 4.1 (A349), 4.2, 4.3 (A380), 4.6 | `simulate.like`, `power.mde` (coupling only) | L |
| A8 | **Timed mode** (sample times known): untimed offsets and phases against timed ones; timed own noise | 1.1, 1.4, 3.2 | `Dataset.timed`, `timed_loadings`, `timed.agreement`, `cosinor` | M |
| A9 | **Repeated samples of a person at different hours**: rotation along the predicted chord, turn and excursion, against the gene sets | 1.3, 3.5 | none (A252, A257 scripts) | M-L |
| A10 | **Person volume**: leverage from split hosts, against the gene sets, with the paired core-loop check | 2.4 | `clocksync.elasticity` | S-M |
| A11 | **Output genes on the host**: rhythmic outputs and their amplitude contrasts | 3.2, 4.4 (part 3) | `Dataset.gene_rhythms` | M |
| A12 | **One-compartment geometry**: dimensionality of a single compartment's states (A340; compass's iota needs anchors); bounds in units of the same organ's adult size | 6.1, 6.2 | `stages.iota` (anchors only), `reference_sizes` | S |
| A13 | **Paired route completions**: the offset against the gene sets (A308 / A451 form), the core-loop offset, the difference between two paired conditions (psoriasis minus atopic), equivalence and MDE of a pooled offset, the difference of two r's (fat-skin minus fat-cell line), twin pairs as units | 1.2, 4.5, 4.6 | `paired` (r against the gene sets only) | S-M |

## Fixes to compass itself, found while porting

| id | fix | status |
|---|---|---|
| F1 | Label permutations are too wide when the arms differ in mean expression (memo, section "Reorganization verdict": organ permutation / bootstrap SD 1.38, z^2 0.57 under no change): align each arm's mean per compartment and gene before shuffling | done (default; p values moved by a median factor 0.99-1.11, `permutation_shift/pvalues.csv`) |
| F2 | Extra-Poisson gene noise enters psi and biases c down (A463 H463.1 PASS; A463b stage A: 22-74 % of psi in GTEx); the estimated gene-noise term over-corrects at small n (H463.2 FAIL) | the parallel agent's A463b stage B; compass adopts its outcome |
| F3 | The responsive-family q95 rule is liberal in bulk and tumour designs (A285: placebo rejection 0.076-0.204); compass applies q95 to both families | paired r: done (f353545); stage 4: conjunction, q95 only removes calls |
| F4 | The paired core-loop difference is reported without the shrinkage the reliability loss predicts (Spearman-Brown, CLAUDE.md gene-drop rule) | done (f353545; host reliability from anchor halvings, >= 4 anchors) |
| F5 | The shape bracket changes every compartment's template (A460 changed the target's); the real-shape null at the design is missing | known limit (memo) |
| F6 | Mouse waveform as the default for mouse data; Cell Ontology graph for anchor families | needs a registered validation; open |
| F7 | The joint reorganization verdict (simulation `reorganization_rule.py`) | done under Poisson noise (aligned rerun: P + standardised gene sets, 0-0.033 under no change, 0.90 at 1 h scatter; memo); recheck after F2 |

**Order constraints.** F1 moves every stage-4 p value. F2 moves psi, c, the noise and coupling axes, and every
simulation compass relies on (stage-1 and gate bounds, the stage-4 gene-set rule, the reorganization rule, A7), all
generated with Poisson noise so far. Calibrations (A7, F7, a rerun of the stage-4 rule) wait for both; A1-A6, A10 and
A13 do not depend on the noise model.

## Outside the pipeline (paper analyses that use compass outputs)
Orderer benchmark (1.1: CHIRAL, CoFE, CYCLOPS); outcome models (5.4); PER1 level (5.5); the oscillator frame (3.4);
pre-mRNA leads (fetal timescale, A338); single-cell dispersion (A408); method simulations of the Extended Data;
cancer-cell purification (CNV calls) upstream of compass.

## Claim by claim

| row | claim (short) | compass now | needs |
|---|---|---|---|
| 1.1 | orderers lose the organ map in working hours | organ offsets (reading) | A8; benchmark outside |
| 1.2 | living organs share a state their cell line lacks | paired r against the gene sets | A13 (difference of r's, twins), F3 |
| 1.3 | the state turns with the hours between biopsies | no | A9 |
| 1.4 | untimed offsets equal known ones | untimed offsets | A8, A4 |
| 2.1 | organs at about threefold volumes | relative amplitude per organ | A5 (composition, RIN) |
| 2.2 | structural cells share the organ's clock; lymphocytes no readable clock | stage 1 C, gene sets, bound | A4 (ranking D), A6 (atlases), A7 (A326 design power) |
| 2.3 | cell types keep the organ's time within about an hour | offsets per type | A2 (spread, R), A6 |
| 2.4 | persons differ in a shared clock volume | per-donor amplitude only | A10, A1 |
| 3.1 | louder organs follow more closely (four species) | c and amplitude per organ | A2 (rho against gene sets); F6 for mouse |
| 3.2 | with known times, own noise grows far less than volume | no | A8, A11, A2; F2 |
| 3.3 | ICU: drive falls, own noise unchanged | per-organ psi and z2 ratios | A2 (kappa), A3, A1; F2 (psi-based, A463b stage B) |
| 3.5 | a 12 h shift turns the muscle clock | no | A9 |
| 4.1 | ICU lowers clock volume | per-organ volume calls | A2 (Q*), A7 (A349) |
| 4.2 | brain death: shared clock, changed order | gate, per-organ calls; arrangement "not testable" (2026-12-04) | A3 (fast-death reference, per-arm excess C), A4 (pair phases), A2 (D_rho), A5, A1, A7; F7 |
| 4.3 | chronic disease moves neither time nor volume | contrast, TOST, donor matching | A5 (RIN), A7 (A380 bounds) |
| 4.4 | amplitudes do not fall with age | contrast with death-type matching | A11, A3 (continuous age), A5 |
| 4.5 | psoriatic lesions about 1 h behind | paired offset, 14 genes, reproduced (2026-12-04) | A13 (gene sets on the offset, psoriasis minus atopic), A1 (core primary) |
| 4.6 | lesions outside skin keep time | paired offset | A13 (equivalence / MDE), A7 |
| 5.0 | tumour keeps the healthy family order except the parenchyma | per dataset only | A6, common spread across runs (ledger gap 9) |
| 5.1 | tumour fibroblasts keep the normal stroma's time, quieter | reading with normal-stroma anchors and cohort strata (to verify by port) | A6 (Part 1 complex pooling) |
| 5.2 | stroma shares one state across cancers | per-cancer gate | A6 (pooled z) |
| 5.3, 5.3b | cancer cells coherent but not on the patient's time; organisation per cancer | stage 1 C and reading per cancer | A6 (matrix, pooled) |
| 6.1 | fetal adrenal clock-like organisation | stage 1 C against the gene sets | A1 (core C), A12 (dimensionality), A5 (composition) |
| 6.2 | fetal lung signal layer; heart and kidney unpatterned | stage 1 C, bound | A1 (gene subsets), A12 (bound in adult-organ units), A5 |

## Status (2026-12-05)
Done in clocksync 013d837 / bd167ed / f353545: A1, A2, A3 (reference group, `exposure=`), A4 (engine of D_rho), A5,
A6, A8 (`times=`, stage 6), A9 (`cs.repeated`, clocksync 09edc94), A10, A12 (own iota), A13 (offset against gene sets, core-loop offset); F1; F3 for paired r
(`paired(n_cal=)`: standardised excess calibrated on placebo swaps, A283 / A285 percentile form beside it; stage-4
calls are conjunctions with their own permutation test, so the q95 rule only removes calls there); F4 (precision
shrinkage beside the core-loop notes); multiple-testing tiers.

F2 decided (user, 2026-12-05, on the handoff `prompts/handoff_gene_noise_compass_2026-12-05.md`, items 1, 3, 4): the
shipped estimator (E0) stays; c is documented as attenuated by gene-level noise (a lower bound); stage 3 reports
`gene_noise_share` (share of psi, `Dataset.gene_noise`) and `coupling_bracket` (c under `extra_poisson="estimate"`,
which over-corrects; the pair brackets c); per-compartment specificity through `Dataset.shared_time` against the gene
sets (stage 3, `reading.shared_time`; without "beyond gene sets" c is a size, not a coupling claim); failed or
collapsed gene-set fits count as reaching the clock in stages 2-4 and exposure (flag above 5 %). Coupling axis of the
contrasts kept on d* (user, 2026-12-05: "d* seems to be the right"; S = z2 V includes host spread, which the body-wide shared-rhythm statistic and the volume axis
already carry); S stays the analysis repo's clock-vs-companion statistic (A463d).
A7 done (clocksync e3b0ba5 and the refinement commit): detection limits per axis, body statistic, exposure trend and
paired offset, refined per compartment by planting (calibration in the memo). F5 done: target-only shape bracket,
real-shape null (paper mode), contamination check at stage 3.
F7 rechecked under gene noise 0.35 (memo): calibrated (0-0.067 without reorganization), power at 1 h scatter 0.233
(0.900 at 0.05). Organ order test chosen by the reference spread (clocksync ba7208c).
Open: A11 (stays outside), F6 (needs a registered validation);
then the port of the paper's claims (proposed order, items 1-5).

## Audit decisions (user, 2026-12-06)
On `reviews/COMPASS_AUDIT_2026-12-06.md` (clocksync `ba7208c`). Numbers-changing items are tested under A464 before they
become defaults; the paper's claims are ported only after A464.
| audit item | decision |
|---|---|
| 1 anchor leak | Anchor-stability guard: if an anchor is called on any axis, re-read with each called anchor out of the host, keep the reading in which the remaining anchors are steady (not called), report both; axes worded "relative to the anchors". With 3 anchors the organs are re-read on the two left, which are reported "not readable after the drop" (A464 H464.1) |
| 2 unequal host spread | Made robust (Welch per-arm variances for Q; S compared on arms matched for host angular coverage); if the robust test keeps < 0.5 of the equal-window power, the statistic prints "needs equal coverage, not met here" instead (H464.2) |
| 3c failed gene sets | Replaces the 2026-12-05 rule: one gene-set loop, a failed set is +inf everywhere, verdict "gene sets not readable" when q95 is not finite, flag from the first failure with the count, host convergence recorded per set |
| 4 D_rho precision | Disattenuated D_rho (each arm's rho divided by the square root of its and the baseline's split-half reliabilities) (H464.3) |
| 5 1 h spread rule | Withdrawn (a round number between A371, 0.16 h, and A379, 1.31 h, never derived). Order tests apply when the reference's split-half reliability (Spearman-Brown, bootstrap 5 % bound) reaches a level set by simulation at power 0.8 (H464.3) |
| 3b / 10 arms differing in gene noise or depth | Gene-noise weight tau2 estimated per arm (H464.4); per-arm gene-noise share and depth flag if it fails |
| 9 "detached" | d* stays the tested axis (2026-12-05); a d* call names the component that moved (lower amplitude / more own noise); "detached" only when psi is itself called |
| 7 "steady" | Fixed, documented margins plus a psi margin (log ratio within ±log 1.5, body psi too); "steady" only when no axis is significant; docstring states it is rarely reachable at real gene noise |
| 8 covariates | Exposure permuted within covariate strata; deterministic matching (sorted candidates, seed ties), caliper, post-match balance table; `adjust` / `stratum` advice removed (H464.6) |
| 6, 11, 14 | Audit's proposal: limits at the BH level, chi-square `_mde_scatter`, exposure limit from its own null SD; targeted warnings with `n_boot_failed` flags; BH over compartments at stages 1 and 3 |
| 12, 13 | Speed cuts (checked for identical values) and structure / docstring, in this round |
| 15 | Recalibration at gene noise 0.35 for clock and non-clock genes, after the fixes (H464.7) |
| 16 | New manifestations, each a separate amendment before scoring: per-arm gate with bound and between-arm pairing-z contrast; iota per arm; single-gene mistiming on the host loadings; bimodal donor subgroups |

Order: (1) failure rule, warnings, structure, speed cuts (no number changes; values checked identical); (2) A464
stage B code and calibration; (3) defaults set by A464's readings; (4) recalibration (H464.7); (5) new manifestations.

**A464 stage B outcome (2026-12-07; numbers in `results_preliminary.md` § A464).** Guard (1): FAIL (3 anchors, reference
anchor losing amplitude: the moved anchor identified in 1 of 9), shipped as flag and wording, no re-read. Spread (2):
FAIL for S and Q, shipped as "needs equal coverage" at a > 1.5-fold host-spread ratio plus a coverage flag; studentised
Q kept (post hoc); the flag misses a 11-15 h vs 08-18 h design (1.3-fold), so arms must be sampled over the same hours.
Reliability gate (5): calibrated, `REL_MIN` 0.355. Per-arm weights (3b / 10): FAIL, fixed weights and the flag (0.15
share, 3-fold depth). Exposure strata (8): uninformative twice (H464.6, 6b), kept as not calibrated with a
covariate-exposure flag. D_rho (4): FAIL in one of four cells (null 0.133), descriptive; the between-arm arrangement is
the order test. H464.7: at gene noise 0.35 a 120-donor design rarely calls a single compartment (amplitude x 0.6 in
0.07, 2 h shift in 0.03) and the printed limits hold only for own noise; known limits in the docstring. For porting:
per-compartment nulls need their limits, and body-wide S comparisons need arms sampled over the same hours. Not done:
run-context refactor (#13, partial), warm-started gene-set hosts; new manifestations (#16) not registered.

**A465 / A466 (2026-12-07).** H464.7's simulated clock was barely above gene noise (couplings 0.04-0.21 against the
GTEx median 0.675); at GTEx-like strength (A466) amplitude x 0.6 is called in 1.00 and a 2 h shift in 0.97, and the
printed limits hold (conservative). Body-wide amplitude (A465): with `times=` a timed host amplitude without
window-driven false calls; untimed only when both arms are sampled round the clock, else "absolute amplitude not
determinable". A "phase spread" flag names what needs equal spread. Fast mode re-profiled: 637 s on 3 workers for the
audit cohort (2,500 s before stage A). Next (user, 2026-12-07): naming, tutorials and a skill decided with the user;
the user ports some results to test ease of use.

## Proposed order
0. F1 decision; F2 from the parallel agent.
1. A1, A2, A3, A5, A13: the systemic-state and lesion figures (3.3, 4.1-4.6) and 3.1, 2.3.
2. A7 and the true-positive ports (A111, A129 mouse perturbations; A257 night shift; A252 biopsies; A123b timed
   GTEx), after F1 and F2: every null with its limit, every positive shown detectable.
3. A6: tumours (5.0-5.3b) and the atlas claims (2.2, 2.3).
4. A4, A8, A9: the method figure (1.1-1.4, 3.2, 3.5).
5. A10, A11, A12.
