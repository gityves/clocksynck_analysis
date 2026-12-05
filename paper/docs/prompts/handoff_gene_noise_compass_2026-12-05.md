# Handoff to the compass session: gene-level noise (port plan F2) and per-compartment specificity (2026-12-05)

From the session that ran A463 / A463b / A463c (user: "let's write it in the handoff, we will see what the other agent
thinks is the best"). Every number below is in `paper/docs/results_preliminary.md` (entries A463 stage 1, A463b stages
A and B, A463c) or in the files named. Decisions marked **open** are yours to propose to the user; nothing in compass
was changed by this session.

## 1. What was found

**The noise model.** `V = L diag(1/n) L'` describes counting noise (Poisson) correctly. What it misses is gene-level
variation across donors beyond counting (the negative-binomial dispersion: log-scale variance 1/mu + tau2). That
variation is projected onto the clock plane (tau2 L L') and, not being in V, is booked as the compartment's own noise
psi.
- Measured on real data (A463b stage A, `plane.gene_noise`, off-plane residual minus its Poisson part): GTEx tau2
  0.032-0.192 per gene (median 0.126, gene-noise sd about 0.35); gene-noise share of psi g = 0.219-0.741 (median 0.420).
  Single cell: median g by family, tumour / healthy: myeloid 0.926 / 0.000, cancer cells (parenchyma) 0.686 / 0.386,
  stromal-vascular 0.459 / 0.238, lymphocytes 0.155 / 0.000; 64 % of single-cell compartments have depth < 2e6, where g
  is a lower bound. tau2 is an upper bound on technical noise (off-plane variation includes non-clock biology).
- Consequence (A463 stage 1, synthetic): shipped psi inflated (ratio 1.28-5.67 for gene-noise sd 0.1-0.35, depth >= 2e6),
  coupling c biased low (-0.03 to -0.43).
- No exact correction. `extra_poisson="estimate"` (E1_est: V += tau2_k L_k L_k') over-corrects at small n and large
  noise (c bias +0.015 to +0.072 at sd 0.35). At depth >= 2e6 the truth lay between E0 (shipped) and E1_est in every
  simulated cell: they bracket c. A calibrated shrinkage E1_cal (kappa tau2) works but kappa must be simulated per
  design (A463c B3 design: kappa 0.90, c bias +0.006, psi ratio 1.067; `scripts/a463c_cal.py`).

**What it touches (A463b stage B, A463c).**

| result type | exposed | outcome |
|---|---|---|
| same-tissue group contrasts (A164, A412) | no: the arms carry the same share (Delta g -0.056 to +0.024, gate 0.15) | unchanged |
| own-variance departure (A294b, B1) | yes | robust under both (clock / matched log ratio 0.969 E0, 3.722 E1_est) |
| clock vs companion gene sets read on c (B2 A271; A423 H423.2; A388) | yes, badly | B2 and H423.2 "sensitive" on c under E1_est; see below why this reading is invalid |
| same, read on S = z2 V (A463c) | partly | clock S invariant (median abs log ratio 0.028 / 0.179 / 0.053); B2 robust; H423.2 passes at E0 (Holm 0.040) and fails at E1_est (p 0.149): dropped as clock-specific as registered; A388 FAIL under both |
| psi between compartments (A440 "loud" cancer cells) | yes | fails under E1_est and E1_cal (2 / 4 cancers): "loud" dropped, "unaligned" stays |
| absolute c, c across organs | yes (biased low) | report with the bracket |

**Why c, S or psi must not be read on companion gene sets.** A random gene set has no coherent own state: nearly all its
own in-plane variance is gene-level noise. Under E0 that sits in psi (fine: c low, as expected). Under any correction
psi goes to about 0 (A463b: matched own variance 0.709 -> 0.023, clock 1.893 -> 0.845), c = S / (S + 2 psi) goes to 1
whatever S is, and the set's own host can collapse: A423 under E1_est, 21 / 600 matched c_HIGH fits have host spread V
about 0 with z2 about 1e8 and S up to 1.4e4 (none under E0); 21 of the 29 sets that reached the clock contain such a fit.
These are failed fits, not draws of a null. Dropping them is not valid either (failures sit in the upper tail); the
valid rule is to count a failure as reaching the clock. The clean fix is a statistic that needs no fit.

## 2. New in clocksync: `Dataset.shared_time` (commit 427dcd4)

Per compartment k, model-free: the gate's statistic restricted to k x host pairs (hosts default: the anchors, k
excluded). Returns per k: `pairing_z` (shared clock-plane covariance over its pairing null; k's donors permuted within
stratum), `p_pairing`, `clock_share`, `p_acrophase`; with `gene_sets={family: [Waveform]}` (e.g.
`pairwise.companions(table, n, "matched" | "responsive", rng, wf)`) every set on the same donors, hosts and permutations:
`z95_<family>`, `p_<family>`, `n_failed_<family>` (an unreadable set counts as reaching the clock). `verdict`: "shares
the host's time beyond gene sets" | "shared, not beyond gene sets" | "shared, not clock-shaped" | "no shared time
detected (uninformative)" | "... (gene sets not read)".
- No factor model: identical under `extra_poisson` "none" / "estimate" (tested); cannot degenerate.
- Agrees with `Dataset.gate(targets=[k], hosts=...)` on clock_cov and clock_share (1e-10). That older method's
  permutation ignores strata and is used by published scripts (sheep, placenta, A241, A436): left unchanged.
- Permutations in the plane's 2-d basis: equal to the direct computation to 2e-15, 14x faster (GTEx-sized design, 27
  targets x 10 anchors, 150 donors, 200 permutations: 2.8 s; about 10 s per gene set at 1000 permutations).
- Calibration (`paper/exploratory/A463_projection_overdispersion/scripts/shared_time_calibration.py`, output
  `output/shared_time_calibration.csv`; 60 synthetic cohorts per case): uncoupled target called "beyond gene sets" 0.017
  (p_pairing < 0.05: 0.017); donor programme shared by every gene: 0.000 called (pairing detected 0.80); weak coupling
  (|z| 0.35, psi 0.4): 0.75 called.
- Caveat: p_acrophase alone passes whenever both compartments oscillate (1.00 in the uncoupled case: chance covariance
  of two clock-shaped compartments lies in the plane). It is read only after p_pairing, as in the gate.
- Tests: `clocksync/tests/test_shared_time.py` (5); full suite 126 passed.

## 3. Proposed for compass (for you to weigh)

1. **Stage 3, per-compartment specificity (gap).** Stage 3 reports c, z2, psi, offset per compartment with no gene-set
   check; the gate's `pairing_z` against gene sets (stage 2) is pooled over all pairs. Proposal: run
   `ds.shared_time(gene_sets=sets)` in stage 3 and require "shares the host's time beyond gene sets" before any
   per-compartment coupling statement; c stays the size.
2. **Never read c, S or psi of companion sets as a null** for a per-compartment level (section 1). Stage 4's
   standardised z of contrasts is less exposed (label permutations within each set) and showed no collapse under E0;
   keep it, but see item 3.
3. **Failed-fit flag.** Stage 3 flags psi at its floor and z2 truncated, not a collapsing host (V about 0 with z2
   unbounded). Stage 4 counts exceptions as z = 0, but a degenerate fit that returns finite numbers enters as a value.
   Proposal: flag it, count it per family, and treat it as reaching the clock (never drop it); warn above about 5 %.
   Harmless under E0 today; necessary if any gene-noise term enters compass.
4. **F2, the estimator: open (the user wants your view).** The other session's recommendation: keep E0 as the reported
   estimator (stable, conservative; no design-free correction exists); define c in the docs as attenuated by
   gene-level noise (a lower bound on clock-state coupling); report the gene-noise share g per compartment beside c
   (`Dataset.gene_noise()`); give the E0 / E1_est bracket wherever an absolute c or a cross-organ c comparison carries a
   claim; specificity only through `shared_time`. Alternatives: E1_cal as default (needs a per-design simulation in every
   run; validated at one design), or E1_est as a sensitivity column. The user also asked earlier to move compass's
   coupling axis to S; under E0 S and c tell the same story for the clock, and S of companion sets is not reliable
   under a correction (section 1).
5. **Single-cell contamination check (missing).** Nothing tests whether a target's coupling could come from ambient RNA
   or doublets carrying the host's clock state (or normal cells under a cancer label, A423 H423.1). `simulate.ambient`
   exists. Needed before any "cancer cells keep the patient's time" call on single-cell data.
6. Optional: companions matched on internal coherence (a tight non-clock module); the clock-shape test covers most of
   this.

## 4. Pending in the analysis repo (not yours, for context)

- A463d (not yet registered): re-read B2, A423 H423.2 and A388 (B1 as a positive control) on `shared_time` against the
  published companion sets.
- METHOD.md note due under A463b (median g >= 0.2): shipped psi includes about 40 % gene-level noise in GTEx; c is
  attenuated; `simulate.like`-based power and calibration are self-consistent on the fitted psi (attenuated scale).
  Wording waits for the F2 decision.
- PAPER_BUILD rows T26 / T28 lose A423 H423.2 as registered support (T28 becomes descriptive, as already recommended).
