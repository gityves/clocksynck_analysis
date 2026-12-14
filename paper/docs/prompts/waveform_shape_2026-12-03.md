# Prompt: waveform-shape assumptions in clocksync (relative amplitudes, acrophases, one-step projection)

You are a fresh agent on the sccc project (read `CLAUDE.md` first: pre-registration, statistics rules, compute
budget, controlled-access data). This is a **thinking and design task**, not an analysis run. The deliverable is a
short design memo (`paper/docs/WAVEFORM_SHAPE_MEMO_2026-12-xx.md`, at most ~3 pages). In it, propose at most two
concrete approaches that either **(a) test whether the waveform assumptions hold in untimed data**, or **(b) correct
for them**, and say honestly if neither is feasible at our sample sizes. Simulations on synthetic data are allowed for
feasibility checks. Do not compute any new statistic on real data: anything on real data must first be registered as
an amendment, with the user's go-ahead.

## The assumption

`clocksync` projects every pseudobulk (donor x compartment) onto a fixed clock plane built from one global GTEx
waveform of 14 clock genes: relative amplitude A_g and acrophase psi_g per gene (`clocksync/src/clocksync/waveform.py`,
`paper/docs/METHOD.md` §1, and the spec `paper/docs/alternative_method/clocksync_spec.pdf`). Each compartment k is then
modelled as a rotated and scaled copy of a shared host state f: beta_k = mu_k + z_k f + e (conformal map;
z_k = gain x e^{i offset}). Own noise e has variance psi_k (sigma_k in the spec). The same A_g, psi_g are assumed for
every compartment (organ, cell type, tumour cells, lesions).

- The **gate** (permuted acrophases) checks that shared covariance is clock-shaped. It does not check that the
  acrophases or amplitudes are exact.
- The user chose the global waveform deliberately: per-organ waveforms gave very low error, and the human waveform
  works in baboon (A41). Do not propose replacing it by per-compartment waveforms as the default.

## What is already known (read these entries in `paper/docs/results_preliminary.md` and `registered_experiments.md`)

**Theory (derived 2026-12-03, A459 / A460 registrations).** A compartment whose true loadings differ from the waveform
is projected as beta = z f + w conj(f) (an ellipse; w = anti-conformal part, from amplitude or acrophase errors alike).
- A conformal fit on a host with centred values h returns z + w rho, where rho = conj(mean h^2) / mean |h|^2 measures
  the anisotropy of the sampled phases. rho is about 0 over the whole day and about 0.78 for GTEx deaths at 08-18 h.
- Whole day: w only inflates own noise (coupling capped at 1/(1 + e^2), e = |w|/|z|).
- Hospital hours: offset bias up to e x |rho| rad.
- A shape shared by two compartments cannot create a paired offset; it only pulls pair phases towards 0 / 12 h.
- Estimating w jointly with z inflates var(z) by 1 / (1 - |rho|^2): about 2.6x at 08-18 h. This is the core reason
  why anything flexible needs many more donors under hospital hours. The user is sceptical of models that need more
  samples than the current requirements, and wants to avoid over-complicating the method.

**Measured.**
- **A459** (timed GTEx, 40 tissues):
  - median noise-corrected e_c 0.094; significant only in brain regions, testis, skeletal muscle (0.30-0.60);
  - e_c <= 0.10 in 20 tissues;
  - e predicts clocksync's hospital-hours gain bias (r 0.42), not its offset bias (r -0.26, unexplained).
- **A460 stage 1:** untimed estimate of w (general map on a leave-one-out host) vs timed truth: complex r 0.78 over the
  whole day, but only 0.48 at 08-18 h (gate 0.5 failed). The untimed rho_hat underestimates the anisotropy.
- **A460 stages 2-3, stress test** (lesion / cancer cells re-read with 58 GTEx tissue amplitude profiles + mouse):
  - psoriatic delay robust on 14 genes; on the core loop lost only under brain / testis / blood profiles (the user
    rules these implausible: different clock organisation, blood has no readable clock);
  - cancer-cell coherence deficit robust; coherence C is nearly insensitive to template amplitudes.
- **A458:** one-step NB likelihood with grid-marginalised host phase (spec §6) on the figure 1 GTEx benchmark, against
  clocksync:
  - 08-18 h, n 80: offsets worse (+0.36 h), amplitudes better (-0.07 log2), about 1000x slower;
  - the "absolute centre" of the sampled arc is not recovered: per-gene baselines absorb it;
  - see the implementation note there for a JAX variant supplied by the user.
- **A139:** refitting acrophases under 08-18 h at n 80 fails.
- **A400c:** mouse genes read with the human waveform: ellipticity 0.125 (core), removed by a mouse waveform.
- **A31:** per-cell-type gene phases vs true time in mouse colon, R 0.98-0.99.
- **A456:** ventilated / brain-dead hosts are elongated (minor/major 0.35-0.47 vs 0.73 in fast deaths), mostly inside the
  clock plane. The current reading is a shared linear non-clock factor plus a clock. An open alternative is a waveform
  change (e.g. glucocorticoids scaling PER1). A rank test (2 vs 3 shared dimensions with general per-organ maps)
  separates a line from a 2-D clock state, but not a shape change from bunched phases.

## Questions to think about

1. Is there a statistic that tests "this compartment's waveform shape equals the reference (or another compartment's)"
   **without times and at hospital-hours designs**, with power at our typical sizes? Typical sizes are 20-100 donors
   per compartment, single-cell pseudobulks of a few hundred to a few thousand cells, 8-12 h sampling windows.
   - Consider higher moments, gene-level cross-compartment covariances, the many-gene structure (14 genes vs 2 latent
     dimensions), and pooling across cohorts that share a compartment but differ in sampling window.
   - Consider using donor amplitude spread (radial direction) instead of phase spread.
2. Can a correction be imported rather than estimated? For example: shape priors from timed references (GTEx tissues;
   mouse colon cell types), hierarchical shrinkage, or a bracket over plausible shapes reported as an interval. What
   would it cost in variance, and when is a bracket (the A460 stress test) the honest answer?
3. Is a one-step model worth revisiting in a reduced form, e.g. NB-based weights inside the two-step projection to
   keep A458's amplitude gain without its offset loss? Or is it a dead end for this paper?
4. Why does clocksync's per-tissue offset error over the whole day anti-correlate with the ellipse prediction (A459
   H459.1)? Is there an estimator-level explanation that matters more than the waveform?

## Constraints for proposals

- Prefer the simplest option that answers the question. State its sample-size requirement explicitly, e.g. through
  1 / (1 - |rho|^2) or a simulation at a real design.
- Every proposal comes with a validation route on timed truth: the GTEx benchmark (`paper/results/figure_1/scripts/method/`,
  08-18 h window design), A459 timed shapes, baboon, mouse colon.
- Brain, testis and whole-blood profiles are not plausible alternatives for peripheral tissues; 14 genes decide,
  core-loop misses are uninformative (user, 2026-12-03).
- Code that would be useful to future users belongs in `clocksync` (public API, tests); paper-only code goes in
  `paper/exploratory/A4xx_<slug>/`.
- Compute: at most 16 workers, ~120 GB summed; long runs via `paper/common/run.sh`.

## Useful files

- `paper/exploratory/A458_onestep_likelihood/scripts/{onestep.py,score_a458.py}` (one-step model, benchmark harness)
- `paper/exploratory/A459_waveform_ellipse/scripts/a459.py` (timed z / w, rho, predicted bias)
- `paper/exploratory/A460_shape_robustness/scripts/a460.py` (general map, alternative profiles, shape
  normalisation, tipping point)
- `paper/results/figure_1/scripts/method/compute_gtex_benchmark.py` (hidden-time benchmark, cached clocksync runs)
- `clocksync/src/clocksync/{waveform,paired,anchored,decompose}.py`
