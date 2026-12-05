# The compass pipeline (`clocksync.compass`), first version (2026-12-03)

**Status.** Software, not a result. Built on the user's decisions of 2026-12-03 (unified pipeline). Software checks on
already-scored public data only (`exploratory/compass_2026-12-03/`); no paper number is re-read here. Porting the
paper's results through the pipeline is the next step, done with the user; flags raised there are investigated case by
case.

## What a user calls
`cs.compass(data, donor, compartment, *, samples, donors, layer, gene_ids, values, lengths, species, stratum, tissue,
anchors, sampling, groups, levels, pairs, controls, covariates, adjust, reference, margins, per_donor, mode, seed,
n_jobs, out_dir)` returns a `Compass` with `pattern`, `shared`, `reading`, `comparison`, `arrangement`, `pairs`,
`donors`, `flags`, `limits`, `summary()` and `to_dir()`. Supported inputs are listed in the clocksync README.

## Stages and the statistic behind each

| stage | verdict | statistic | when negative |
|---|---|---|---|
| 1 pattern | clock-shaped / not detected | signed coherence C, per-gene permutations within strata (the L1 test) | smallest clock detected in >= 80 % of injections (global units + brain cortex / lung / liver) |
| 1b shared state | two-dimensional / undecided | iota from anchor cross pseudo-covariances (own and counting noise drop out); reference: a clock at the declared design | undecided is stated as a limit |
| 2 shared time | gate passes / fails | `Dataset.gate` | smallest shared clock the gate detects; nothing further is read |
| 3 reading | coupling, amplitude, offset, psi, template-free volume, capture | `Dataset.fit`, `Dataset.template_free` | flags: boundary, loading below noise, capture < 0.8, no pattern |
| 4 comparison | detached / quieter / noisier / shifted (and their opposites), steady, undecided | `Dataset.contrast` (arm host prior, host gate per arm), Holm over the four axes, companions on the same permutations, TOST within margins | excluded regions per axis |
| 4 arrangement | reordered / kept or undecided / not testable | circular correlation of arm offsets against label permutations; not testable when the reference compartments share one phase (spread < 1 h, the pair-phase rule) | |
| 4 robustness | robust to shape / fragile | every call re-read with plausible GTEx shapes (A460 set minus brain, testis, blood; k-medoids in fast mode) | fragile calls flagged |
| 4 channels | flags | host anisotropy per arm (bound on an offset bias: 0.30 x the anisotropy difference, A459 upper peripheral ellipticity), spread ratio for psi calls, template-free amplitude ratio against the template's | |
| 5 donors | phase, amplitude per donor | declared-window centre (radius from the tangential spread, side from mid-window) | flag: window-dependent; gauge of the reference anchor |

Defaults: margins d* +-0.10, amplitude ratio 0.8-1.25, offset +-1 h; covariates matched 1:1 within stratum when the
standardised difference (numbers) or total-variation distance (categories) exceeds 0.25, the pooled estimates kept.

## Units of the bounds
1 global unit is the clock-plane amplitude of the global GTEx waveform (its tissues' mean lam is 1). Tissue sizes are
the norms of the tissue waveforms' log amplitudes over the global one (`reference_sizes`): brain cortex 0.51, lung
1.06, liver 1.80, whole blood 0.20. (The index entry `lam_ref` is a projected radius that includes noise, not a size.)

## Anchors
`anchors="auto"` reproduces the paper's primary rule for a new dataset: families (mapping, Cell Ontology label, name,
markers), then the A17 selection on the shipped learning table (17 studies, 13 tissue groups). Leaving the target's
own study out, it reproduces the frozen paper anchors in 68 of 70 targets (islets: endothelial and stellate differ).
For a paper dataset whose study is in the table, the selection includes that study and can differ (heart DCM:
endothelial in place of neuron); the migration will use the frozen table.

## Mouse waveform (shipped, not a default)
Fitted on Deota 2023 (ad libitum, 382 samples), Wolff 2023 (180) and Manella 2021 controls (72), group = study x tissue.
Leave-one-study-out fits differ from it by 0.07-0.28 h in median acrophase (SD of log amplitude ratio 0.04-0.13);
the human GTEx waveform differs by 0.77 h (0.36). Zhang 2014 (downloaded, `zhang2014/PROVENANCE.md`) is kept for the
organ-size table and a held-out check. Using it as the mouse default needs a registered validation.
Source: `exploratory/compass_2026-12-03/output/mouse_waveform/loso.csv`.

## Software checks (fast mode; `exploratory/compass_2026-12-03/output/<name>/`)
| example | configuration | check |
|---|---|---|
| tpm | GSE233242 TPM matrix + sample sheet, transcript lengths, pairs tumour / normal, per-donor time | per-donor phase vs recorded resection hour: Spearman 0.585, median error 1.28 h (V25.5 arc order: 0.558, 1.12 h) |
| arrays | GSE205155 Agilent log2 probes + sample sheet, pairs dermis / epidermis, stratum subject | paired offset -1.52 h (paper's untimed reading -1.58 h, ledger 1.4) |
| table | heart DCM pseudobulk + donor table, companions, covariate matching | every stage runs: 7 of 9 compartments patterned, gate passes, age unbalanced (0.46) so 36 matched donors; no call in fast mode; arrangement kept (rho 0.90, p 0.96) |
| organs | GTEx v10 counts, 12 tissues, fast deaths (no time of death read), sex contrast with age | bulk-organ host (10 peripheral organs; brain cortex and pituitary read on it), 244 donors, iota 0.20 (two-dimensional), brain cortex offset -2.2 h; no sex call; arrangement not testable (reference spread 1.0 h) |
| cells | GSE144735 h5ad (27,414 cells), author labels joined with sample type | cells path: 82 pseudobulks from 6 patients; gate fails, excluded a shared clock >= 1.5 global units |

## Changes of 2026-12-04 (user decisions)
- **Gene-set companions** (`gene_sets=True`, default): stages 1, 2 and 4 are also read on expression-matched and on
  glucocorticoid / immediate-early sets carrying the waveform's amplitudes and phases (`pairwise.companions`, the
  paper's families; 20 per family in fast mode, 200 in paper mode). Stage 1: C against each family's 95th percentile
  per compartment. Stage 2: the gate's pairing z against the sets' (same donors, anchors, permutation seed). Stage 4:
  z = estimate / SD of its label-permutation null, per axis, against each family's 95th percentile of |z| (30
  permutations per set in fast mode, 100 in paper mode; a set without an estimate counts as z = 0); a significant,
  compartment-specific axis that does not beat both is "moves with gene sets", undecided (never steady), not a call. Without genome-wide counts no call is made (flag);
  `gene_sets=False` skips the check (flag). Inputs keep every gene by default.
- **Core-loop check**: the random three-gene drop null is retired (nearly bimodal clock-gene phases: a random drop
  does not perturb the plane like the trio drop). A call lost on the core loop is attributed to PER1/PER2/NR1D1 only
  when the paired 14-gene minus core-loop difference (the same donor bootstraps for both readings, sign of the full
  effect; 50 in fast mode, 500 in paper mode) excludes 0; otherwise "not decided: precision or the removed genes".
  The reliability-predicted shrinkage (Spearman-Brown) is printed beside each core-loop note since 2026-12-05
  (host reliability from random anchor halvings; needs >= 4 anchors). CLAUDE.md updated.
- **Stage-4 gene-set statistic, chosen on simulations** (`exploratory/compass_2026-12-03/scripts/gene_set_rule.py`,
  output `gene_set_rule/rates.csv`; 30 cohorts per scenario, 120 donors, hospital hours, 20 sets per family). Call
  rate of the changed compartment, R0 no check / R1 raw |estimate| / R2 standardised |z| (adopted) / R3 signed z:

  | scenario (truth) | axis | R0 | R1 | R2 | R3 |
  |---|---|---|---|---|---|
  | amplitude x 0.6 (change) | volume | 0.633 | 0.167 | 0.633 | 0.600 |
  | amplitude x 0.6 (change) | coupling | 0.567 | 0.567 | 0.467 | 0.400 |
  | amplitude x 0.8 (change) | volume | 0.167 | 0.033 | 0.167 | 0.167 |
  | phase 2 h later (change) | offset | 0.667 | 0.000 | 0.667 | 0.667 |
  | none | noise | 0.100 | 0.000 | 0.033 | 0.000 |
  | broad non-clock programme (no clock change) | noise | 0.700 | 0.033 | 0.067 | 0.033 |
  | broad non-clock programme (no clock change) | coupling | 0.600 | 0.600 | 0.367 | 0.267 |
  | glucocorticoid-like pulse incl. PER1/2, NR1D1 | noise | 0.800 | 0.500 | 0.600 | 0.433 |
  | glucocorticoid-like pulse incl. PER1/2, NR1D1 | coupling | 0.300 | 0.300 | 0.133 | 0.133 |

  The raw rule (first version) removed most true volume calls and every true shift (sets without a rhythm give
  offsets anywhere in +-12 h). The standardised rule keeps the power on volume and offset (coupling 0.567 -> 0.467)
  and removes most false noise calls from a broad programme. Not caught by any gene-set rule: part of the coupling
  drop from non-clock variance added in one arm (the sets carry no host coupling in either arm) and most of the noise
  increase from a pulse that also moves PER1, PER2 and NR1D1 (the core-loop check is the route there). An unchanged
  compartment is called in <= 0.033 of cohorts under every scenario and rule.
- **Gate clock-shape null**: kept (user, 2026-12-04): the gene sets already test the shared time's specificity at
  stage 2, so they are not used a second time inside the gate. Previously open: the gate's clock-shape p shuffles acrophases across genes. The gene-set reading
  of stage 2 asks a different question (are the clock genes special among genes with their expression?), so it is
  reported beside the gate, not in its place. Both are to be compared on the paper datasets during the port.
- **Flags during the port**: every flag raised on a paper dataset is investigated to decide whether the pipeline or
  the result changes (user); no registered audit before the port.

## Paper claims through compass (2026-12-04; software check, fast mode; `scripts/claims.py`, `output/claims/`)
One call each, data from the paper's loaders.

| claim | compass | paper |
|---|---|---|
| psoriasis A54 discovery (9 series, 465 pairs) | r 0.372 (p 0.002), offset -1.48 h (p 0.002); 9 of 9 gated; r above matched (q95 0.162) and responsive (0.281) sets | r 0.358, offset -1.50 h, pseudo q95 0.154 |
| psoriasis A54 held-out (129 pairs) | r 0.165 (p 0.108), offset -1.02 h (p 0.008); 6 of 7 gated; r below the gene sets | r 0.156 (p 0.107), offset -0.93 h (p 0.008) |
| brain death, A317 form (2026-12-05; `baseline="Fast death"`; Hardy 0 arms vs Hardy 1-2, 12 tissues, 66 pairs) | order vs fast deaths: D_rho +0.608 (rho 0.74 post-mortem vs 0.13 organ donors), p 0.020, |z| 2.45 vs gene sets 2.37 / 2.16: reordered (narrowly beyond the matched sets); baseline spread 1.32 h; joint offsets p 0.074; shared rhythm, own noise, coupling not called | A317: D_rho 0.621 (0.678 vs 0.057), matched q95 0.092, responsive 0.152 |
| brain death A132b (POST HOC; Hardy 0, 12 body tissues, 380 donors) | gate passes; arrangement not testable: the organs share one phase in the post-mortem arm (spread 0.82 h, the pair-phase rule); one call: lung more coupled and 1.73 h later in organ donors (offset robust to shape and kept on the core loop; coupling not kept on the core loop) | order vs fast deaths rho 0.678 (post-mortem) vs 0.161 (organ donors), p 0.008 |

Differences in design: compass compares the two Hardy 0 arms directly on anchored offsets; A132b compared each arm with
fast deaths on anchor-free pair phases (65 pairs). The paired route checks r, not the offset, against the gene sets.

## Reorganization verdict (simulation, 2026-12-04; not yet in compass)
User: the brain-death claim is a difference in organisation between arms, testable even when the organs share one phase
in the reference arm. Simulated cohorts (`scripts/reorganization_rule.py`, output `reorganization_rule/rates.csv`):
around the clock, three anchors and eight organs within about 1 h, 60 donors per arm (40 / 80 where stated), 20 sets
per family, 30 cohorts per scenario. Call rates:

| scenario (truth) | per compartment* | joint, permutation (P) | P + gene sets | joint, bootstrap + chi^2 (B) | B + gene sets |
|---|---|---|---|---|---|
| none | 0.067 | 0 | 0 | 0.033 | 0 |
| organs shifted N(0, 0.5 h) (change) | 0.233 | 0.033 | 0.033 | 0.633 | 0.100 |
| organs shifted N(0, 1 h) (change) | 0.433 | 0.300 | 0.300 | 0.933 | 0.633 |
| one organ 2 h later (change) | 0.533 | 0.100 | 0.100 | 0.967 | 0.200 |
| amplitude x 0.6 in the case arm | 0.067 | 0 | 0 | 0.033 | 0 |
| same, 40 vs 80 donors | 0.067 | 0 | 0 | 0.167 | 0 |
| broad non-clock programme | 0.067 | 0 | 0 | 0.100 | 0 |

\*Any compartment with an offset p < 0.0125 beating both families' |z| q95 (near compass's Holm over four axes),
computed from `draws.csv.gz`.

**The arms of this simulation differed in the anchors' mean expression** (simulated separately), and this widens the
label-permutation null. Check on 12 null cohorts per variant (`scripts/permutation_batch_check.py`, output
`reorganization_rule/batch_check.csv`): organs, permutation over bootstrap SD 0.98 and mean z^2 1.00 with equal arm
means; 1.38 and 0.57 with different anchor means (anchors 1.43 and 0.70). Every stage-4 permutation p is therefore
conservative when arms differ in mean expression; the fix (arm means aligned before shuffling) is the compass default since
2026-12-05 (next section). Bootstrap SDs miss the shared host and fall short with 40 donors, so B alone is liberal; with the gene sets
it stays at 0 under no change, but its calibration then rests on the sets alone (on them the bootstrap SDs give mean
z^2 2.24 under no change). The rule is chosen after the permutation fix and the noise-model decision (A463b).

**Rerun with aligned permutations (2026-12-05; `--permutation aligned`, output `reorganization_rule_aligned/rates.csv`;
same cohorts and seeds).** Joint permutation route P (plain -> aligned) and P with the standardised gene sets (P_sets_z,
the form compass uses for "offsets (joint)"):

| scenario (truth) | P plain | P aligned | P_sets_z aligned |
|---|---|---|---|
| none | 0 | 0 | 0 |
| organs shifted N(0, 0.5 h) (change) | 0.033 | 0.400 | 0.333 |
| organs shifted N(0, 1 h) (change) | 0.300 | 0.900 | 0.900 |
| one organ 2 h later (change) | 0.100 | 0.700 | 0.600 |
| amplitude x 0.6 in the case arm | 0 | 0 | 0 |
| same, 40 vs 80 donors | 0 | 0.033 | 0.033 |
| broad non-clock programme | 0 | 0.067 | 0.033 |

The plain permutations' width cost most of the power; aligned, P with the gene sets keeps every no-change scenario at
<= 0.033 and detects the 1 h scatter in 0.90 of cohorts. The bootstrap route is not needed. Compass's joint offset
verdict (aligned permutation p, then standardised gene sets) is the rule; still Poisson noise, so it is rechecked
once F2 (A463b) is adopted.

## Changes of 2026-12-05 (clocksync 013d837, bd167ed)
- **Aligned permutations (F1)** are the default: in permuted fits each donor keeps its true arm's intercept group and
  stratum centring; observed statistics and bootstraps are unchanged. Shift of the p values already read
  (`output/permutation_shift/pvalues.csv`, median aligned / plain ratio per axis): GTEx brain death 1.01-1.11, organs
  1.00-1.02, heart table 0.99-1.08; counts of p < 0.05 unchanged up to one per axis.
- **New stages and outputs:** core loop beside the 14 genes at every stage (`C_core`, `{col}_core`); per-compartment
  own iota (stage 1); sample-level covariates (RIN and similar) adjusted per row; statistics over the compartments
  (`body.csv`: shared rhythm, own noise, coupling, joint offsets, excess over the matched sets, kappa) with gene-set
  companions; order against a `baseline=` group (D_rho, anchor-free pair phases); person volume (stage 5); paired
  offset against the gene sets with the core-loop offset; `cs.pool` over runs.
- **Multiple testing:** statistics over the compartments are the primary family (Holm, `p_holm`); per-compartment calls
  are exploratory (BH over compartments x axes) unless listed in `declared=` (Holm over the declared set,
  confirmatory); a floored permutation p is replaced by min(p, normal tail of z).
- Psoriasis discovery, paired route (`output/claims/psoriasis/pairs.csv`): offset -1.48 h [-1.91, -1.06], |z| 6.85 vs
  gene sets 1.91 / 1.50: shifted (later); core loop -0.97 h (p 0.005; A347 -0.96 h).

## Repeated samples (`cs.repeated`, 2026-12-05; check `scripts/repeated_a252.py`, output `repeated_a252/pooled.csv`)
A252 through the public function (its loader, 2000 permutations, 200 sets per family): H252.1 rho 1.265 (null SD
0.219; A252 1.265, 0.215), H252.2 rho 2.970 (0.241; A252 2.970, 0.237). **Post hoc flag for the user:** on the
calibrated gene-set test (standardised excess against the same permutations; A285's concern about the responsive
family in small designs), H252.1 is clock-specific against matched sets (p_cal 0.005) but not shown against
responsive sets (excess t 3.24, p_cal 0.070); A252 used "above the q95" (no responsive set of 200 reached rho), and
A285 did not restate A252. H252.2 stays clock-specific on both families (p_cal 0.005 each). Not entered in the
results file: a calibrated restatement of A252 would be its own amendment.

## Gene noise, detection limits, shape and contamination (2026-12-05; clocksync bd1c340, e3b0ba5)
- **Gene noise (F2, user decision on the A463 handoff, items 1, 3, 4).** The shipped estimator stays; c is attenuated
  by gene-level noise (a lower bound). Stage 3 gives `gene_noise_share` and `coupling_bracket` (c under
  `extra_poisson="estimate"`, which over-corrects), and per-compartment specificity from `Dataset.shared_time` against
  the gene sets; failed or collapsed gene-set fits count as reaching the clock. Coupling axis of the contrasts: d*
  (user, 2026-12-05); S is the analysis repo's clock-vs-companion statistic (A463c / A463d).
- **Detection limits (A7).** Each per-compartment axis carries the change detected at 80 %: (threshold + z_0.8) x the
  permutation-null SD, threshold = max(significance after the tier's correction, gene-set q95), then refined by
  planting the limit (`power.spike`) and re-reading the null SD, which widens when the arms truly differ. Calibration
  (`scripts/mde_check.py`, `output/mde_check/rates_analytic.csv` and `rates.csv`; 40 simulated cohorts, 120 donors,
  hospital hours, a well-coupled organ and a weakly coupled T cell; the limit times m planted in the case arm):

  | target, axis | power at the limit, analytic | refined | no change (m = 0) |
  |---|---|---|---|
  | organ, coupling | 0.564 | 0.750 | 0.000 |
  | organ, amplitude | 0.775 | 0.825 | 0.000 |
  | organ, own noise | 0.850 | 0.800 | 0.000 |
  | organ, offset | 0.550 | 0.725 | 0.025 |
  | T cell, amplitude | 0.575 | 0.750 | 0.025 |
  | T cell, own noise | 0.900 | 0.925 | 0.025 |
  | T cell, offset | 0.700 | 0.800 | 0.025 |
  | T cell, coupling | 0.556 (9 cohorts) | 0.500 (8) | 0.000 |

  The T cell's coupling limit lies beyond its coupling in most cohorts (no detachment detectable; now printed so).
  Refined limits are close to 80 % but still slightly optimistic for coupling and offset (0.725-0.75, about one SE
  under). The statistics over the compartments, the exposure trends and the paired offset keep the analytic limit.
- **Shape (F5).** The bracket reads only the called compartment under each alternative profile
  (`Dataset(shapes=)`), as A460 did. The real-shape null (`stages.shape_null`; paper mode, 30 data sets) simulates the
  design with GTEx tissue shapes and no difference between the arms (the arms' host spreads matched as sampling
  windows) and flags a called axis whose false-call rate exceeds 10 %. Not yet calibrated beyond unit tests.
- **Contamination (handoff item 5).** For a non-anchor that shares the host's time: an upper bound on the share of its
  counts from the donor's other compartments (genes it does not express, cross-fitted over donor halves; unit test:
  0.033 and 0.103 for planted 3 % and 10 %) against the share at which an uncoupled compartment reaches its shared
  time (`stages.contamination_reach`; unit test: a T cell made of 20 % soup needs 0.22). Flagged when the share needed
  is within twice the bound.

## Reorganization verdict under real gene noise (F7 recheck, 2026-12-05; `scripts/reorganization_rule.py --permutation aligned --tau 0.35`, `output/reorganization_rule_aligned_tau0.35/rates.csv`)
Same 30 cohorts per scenario as the aligned run (8 organs within about 1 h, 60 / 60 donors, around the clock, depth
2e6), with gene-level noise SD 0.35 on every gene (clock and gene sets alike; the GTEx median of A463b, itself an upper
bound since off-plane variation includes non-clock biology) instead of 0.05. Rate of compass's call (joint distance,
permutation p, |z| above both families' q95; `P_sets_z`):

| scenario | gene noise 0.05 | gene noise 0.35 |
|---|---|---|
| null | 0.000 | 0.033 |
| scatter05 | 0.333 | 0.033 |
| scatter1 | 0.900 | 0.233 |
| shift2 | 0.600 | 0.167 |
| quiet06 | 0.000 | 0.033 |
| quiet_uneq | 0.033 | 0.000 |
| broad | 0.033 | 0.067 |

Calibration holds (0-0.067 without a reorganization), power does not: a 1 h scatter of the organs is found in 0.233
of cohorts instead of 0.900. Gene-level noise widens every organ's offset. The two runs bracket real data (gene noise
between 0.05 and at most 0.35); the detection limit compass prints for the joint distance (RMS scatter, h) is the
design-specific answer, and a "not detected" must be read against it. The per-organ route stays at 0 in both.

## Known limits of this version
- The real-shape null has no calibration of its own yet (unit tests only), and is off in fast mode.
- Detection limits are refined for the per-compartment axes only.
- Cell Ontology route uses labels (CELLxGENE `cell_type`), not the ontology graph.
- Per-donor phases are in the reference anchor's gauge; mouse data use the human waveform by default.
