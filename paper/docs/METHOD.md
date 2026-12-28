# Method (as implemented; module names of `clocksync` as of 2026-12-22)

The code as it stands. `clocksync/docs/compass.md` explains how to read a run, `clocksync/docs/calibration.md` lists where each threshold
comes from.

## 1. Pseudobulks and the clock plane (`io.py`, `inputs.py`, `_core/plane.py`, `waveform.py`)
- **Pseudobulks.** One per donor x compartment (cell class), with these columns:
  - the summed counts of the 14 clock genes of the GTEx waveform;
  - the summed genome-wide depth;
  - n_cells.
  - A stratum (study x assay, region) carries one intercept per compartment.
- **Reference waveform.** log E[y_g] = m_g + lam amp_g cos(phi - psi_g), fitted on GTEx with time of death
  (`clocksync/data/gtex_waveform.npz`; mouse data: `mouse_waveform.npz`, fitted on timed mouse tissues). Its relative amplitudes and acrophases are taken as conserved.
  - It is used only to project and to gate.
  - It is not re-estimated from the data, because gene loadings are not identified from between-donor covariance
    when sampling does not cover the day.
- **Projection.** y_g = log(max(count_g, 0.5) / depth), centred over genes, projected by weighted least squares onto
  the plane X_g = amp_g (cos psi_g, sin psi_g):
  - the projection gives one complex coefficient beta per pseudobulk;
  - Poisson measurement covariance V = L diag(1/count) L^T;
  - a constant offset of a compartment shifts beta by a constant.

## 2. Gate (`Dataset.gate`, `_core/gate.py`, model-free)
Cross-covariances C_kl of the centred log fractions of compartment pairs across donors carry only shared variation.
- `clock_cov`: the projection of C_kl onto the clock plane, against shuffled donor pairing. Is there shared signal?
- `clock_share`: the same projection as a share, against permuted acrophases. Is the shared signal clock-shaped?
- A fit passes when both p < 0.05. A failing fit is uninformative, never "decoupled".
- Gate power for failures: A17 step 5 (`power.gate_power`).

## 2b. Reading companion tests: specificity, not detection (2026-12-21)
Three questions are answered by different statistics and reported separately:
| question | statistic | role |
|---|---|---|
| Is there a clock-shaped state? | shape tests: signed coherence C against gene-wise permutation, LR' | detection |
| Is the effect specific to the clock genes beyond generic shared variation? | companions: expression-matched and responsive pseudo-waveform sets through the same pipeline | specificity |
| Does the state follow time of day? | timed cohorts (recorded surgery hour, GTEx time of death) | time |
- Companion sets also share person-level variation (cohort, handling, inflammation, stress), and the responsive sets follow
  systemic cues, time of day included. In an untimed design of tens of donors this shared variation can be as large as the
  clock's, so a clock that is present can fail to exceed them.
- A failed companion test therefore reads "not shown clock-specific", never "no clock" or "not linked to the clock". Detection
  rests on the shape tests; time rests on timed data. Companions remain required for group and disease contrasts, where
  generic person-level variation can create a difference on its own (CLAUDE.md, statistics).
- Before writing "not clock-specific", state the smallest change the gene sets would have let pass. If it is larger than a
  change that matters (20 % of amplitude, 1 h), the verdict is "not decided" (A620: 62 of 70 failed checks). The lesion route
  of the compass tested only a GAIN of clock variance until A621; it now reads both directions and gives the change needed to
  pass. In three real lesions it sees a 20 % loss in at most 0.14 of draws (A621).
- With recorded times the clock clears its companions easily (A200, breast surgery: rho 0.558 against pseudo-clock q95 0.215):
  the weakness is the untimed design at our sizes, not the companions as such.
- Worked example, breast tumour stroma: fibroblasts are clock-shaped (C 0.668, 69 patients; A492) and the stromal classes share
  one state (anchor median c 0.654; A513), but the shared time is not beyond matched sets after correction over 13 cancers
  (A427 P2: z 1.92, one-sided p 0.027, Holm 0.109). In a timed bulk cohort the same tissue reads the surgery hour beyond
  pseudo-clock sets (A200; tumour alone 0.517, adjacent normal 0.528; a different cohort, so supportive, not a proof for the
  single-cell units). Reading: clock-shaped, coupled, not shown clock-specific in the untimed single-cell data.

## 3. Host state and coupling (`Dataset.fit`, `_core/factor.py`, `_core/host.py`)
- **Factor model.** beta_i = mu_g + M(z_k) f_s + e_i, with e_i ~ N(0, psi_k I + V_i) and f_s ~ N(0, Sigma_f).
  - Exact EM (SQUAREM) gives the donor host state f_s, with its posterior mean and covariance S_u.
- **Anchored host** (A17).
  - The host is fitted on anchor compartments only.
  - Anchor families are learned leave one study out from the model-free pair coherence:
    the |complex correlation| over shared donors, minus a shuffled-pairing null,
    pooled by DerSimonian-Laird.
  - Sensitivity: the fixed stromal-vascular rule, with neurons in CNS tissues.
  - An anchor's own host leaves it out.
- **Coupling** of compartment k: regression of its beta on the host posterior means, with intercepts per stratum.
  - Small-sample corrections: |z|^2 minus tr cov(z); psi raised by its degrees of freedom.
  - c_k = |z|^2 V / (|z|^2 V + 2 psi), where V = tr(cov f + mean S_u) is the host spread.
  - c is a variance share, so it depends on the host spread (sampling times). It is compared within a fit; across
    groups it is compared at a common spread (below).
  - **What c measures (A104, A271 Part B; note 2026-11-16).** c is the fidelity of the alignment to the shared state
    (a signal-to-noise ratio), not an entrainment strength. With own amplitude A = sqrt(|z|^2 V + 2 psi), c rises with A
    whenever the unaligned scatter 2 psi grows more slowly than the aligned variance |z|^2 V. Two sources of
    misalignment between persons scale oppositely with amplitude:
    - period mismatch (detuning) between a compartment and its driver: the entrained phase angle varies as about
      d omega / K, and with K proportional to 1 / A (amplitude-rigidity, Abraham 2010) its variance grows with A, so c
      falls with A (the A104 prediction);
    - phase noise (molecular, local): the stationary phase scatter of a coupled oscillator is about sigma^2 / (K' A) for a
      restoring rate proportional to amplitude, so it falls with A and c rises with A; a systemic drive that raises
      both amplitude and alignment gives the same sign.
    The sign of rho(A, c) across compartments therefore indicates which source dominates; it does not by itself measure
    rigidity or the speed of re-entrainment. Absolute c is not compared between compartment classes of different
    expression: report the excess over the compartment's own companion families (A263 Part B).
- **Relative amplitude and offset:** |z_k| and arg z_k, reported reference-free (each minus the mean over
  compartments).
- **Intervals:** donor bootstrap with the host refitted.
- **Boundary** (ML psi at its floor): a lower bound by test inversion at the real design (`anchored.lower_bound`).
- **Identity diagnostics:**
  - free-vs-anchored host agreement and the bootstrap stability of the host, from the complex correlation of host
    states;
  - a fit with stability < 0.8 is flagged.

## 3b. Dynamical reading: organs as damped oscillators driven by the body's rhythm (2026-11-28)
Interpretation layer, not part of the estimator. An organ's clock state z (clock plane: angle = phase, radius =
amplitude) is read as a linear oscillator driven by the body's rhythm h(t):

  dz/dt = (-lambda + i omega) z + K h(t) + xi(t)

omega the organ clock's frequency (about 24 h), lambda its damping (relaxation of a perturbation), K the drive (how
strongly the body's rhythm reaches the organ), xi local noise of strength sigma. Stationary state:
z(t) = G h(t) + eta(t), with transfer function G = K / (lambda + i detuning) (about K / lambda) and eta an
Ornstein-Uhlenbeck fluctuation of variance sigma^2 / (2 lambda). K does not enter the fluctuation.

| text term | dynamical term | clocksync quantity |
|---|---|---|
| volume at which the organ receives the body's time | gain \|G\| at 24 h | relative amplitude \|z\| (gain), S = z2 V |
| the organ's offset | phase lag arg G | arg z |
| the organ's local fluctuation | stationary variance sigma^2 / 2 lambda | psi (D = 2 psi) |
| how closely the organ keeps the body's time | forced share \|G\|^2 V / (\|G\|^2 V + 2 psi) | coupling c |
| drift in hours | phase jitter about sqrt(psi / S) / omega | implied phase SD |

**Fingerprints** (slope b of log psi on log gain^2 across organs; kappa = the same within an organ across a condition):

| organs or conditions differ in | gain | fluctuation | b / kappa |
|---|---|---|---|
| drive K | proportional to K | unchanged | 0 |
| damping lambda | 1 / lambda | 1 / lambda | 0.5 |
| a readout scale on the whole state (dilution, per-cell amplitude, fewer clock cells) | scale | scale^2 | 1 |

**Gene-level noise lowers the ladder (2026-12-22).** The values 0, 0.5 and 1 are those of the clock state's own variance. psi also holds
noise of single genes, which follows no oscillator: a share of about 0.45 in GTEx (A463b, A549). Within an organ across a condition the
expected slopes are then about 0, 0.26 and 0.49, and a slope near 0 no longer excludes damping. Take that noise out first
(`extra_poisson="estimate"`, which over-corrects, or `common/clock_strength.py`, which puts it into the measurement covariance).

**What the slope identifies (2026-12-01).** With k, l, r, g the logs of K, lambda, the readout scale s and sigma, and
detuning small: log gain^2 = X = 2k - 2l + 2r (parts A = 2k, B = -2l, C = 2r) and log psi = 2g - l + 2r = 0 A + 1/2 B +
1 C + 2g. Hence, with no assumption on how the sources covary across organs (or conditions):

  b = 0 s_K + 1/2 s_lambda + 1 s_s + beta_sigma,  s_j = cov(part_j, X) / var(X) (s_K + s_lambda + s_s = 1),
  beta_sigma = cov(2g, X) / var(X).

- Independent sources, sigma fixed: the s_j are the shares of the gain variance, b = (V_l / 2 + V_r) / (V_k + V_l + V_r),
  and b is a mixture on the ladder (damping alone 0.5 whatever lambda's value; detuning only raises it, to
  (1 + detuning^2 / lambda^2) / 2). At b = 0.22: drive carries 56 % (drive + damping) to 78 % (drive + readout scale)
  of the gain variance; the interval (-0.01 to 0.42) excludes pure damping and pure readout scale, not a large damping
  share, and pure damping only if gene-level noise is a small part of psi in the baboon data (not measured). Across human organs
  with that noise taken out the slope is -0.007 (-0.273 to 0.270; A463b, untimed), which does exclude 0.5.
- Correlated K and lambda: the s_j are covariance shares, not bounded in [0, 1]; K proportional to lambda leaves gain
  unchanged.
- beta_sigma is the assumption: if louder organs carry less local noise (beta_sigma < 0), damping can read as drive
  (damping alone with beta_sigma -0.28 gives 0.22); if noise arrives with the drive (sigma^2 proportional to K^2),
  drive reads as a readout scale (b = 1). Between organs, "mostly drive" therefore assumes sigma does not fall with
  volume. Within an organ across a condition (kappa, A412) the organ's own lambda, sigma and s cancel, and only a
  condition changing several of them in compensation remains: the cleaner drive test, if gene-level noise is taken out. For intensive care
  and COPD the test is then not decidable at the sizes at hand (A549). Re-alignment times (about
  1 / lambda) against volume would measure s_lambda directly (A201: aortic classes re-align alike, descriptive).

**Measured.** Clock across baboon organs, timed: b_t 0.23 (A395, A407), below every rhythmic output set (0.49-0.99, which
read as a readout scale); not cell sampling (A408); in the
hepatocyte Bmal1 KO liver under ad libitum feeding the fluctuation stays (A417, descriptive); conflicting feeding: kappa
0.50 (A415), as if conflict also changed the damping. Reading: organs differ mainly in
drive K, not in damping or noise; the organ's own fluctuation is about fixed and coupling follows the drive.
**Where the difference between organs sits (2026-12-22).** Over 23 organs the log volume in pre-mRNA follows the log volume in mature mRNA with a
slope of 1.05 (0.98 to 1.12; A548). The gain is therefore set at or before transcription, and mRNA lifetime is not part of the readout scale
s that separates organs. Drive, damping and the share of cells that carry the clock remain.
**Conditions in people (2026-12-22).** Intensive care and COPD lower the shared rhythm (-0.73 and -0.45 in log variance). The own fluctuation
falls by 0.27 (-0.74 to 0.19) and 0.06 (-0.60 to 0.47): drive, damping and dilution are not told apart (A549). The kappa of -0.05 first read
for intensive care (A412) contained the gene-level noise.
**Intensive care fits a weakened drive; it does not prove one (corrected 2026-12-22).** Ventilated donors have lost the time of day: internal time
follows the hour of death with R 0.14, against 0.63 in sudden deaths (A27, A314). In the model, weaker daily signals lower S and leave psi. S falls by
0.73 and psi by 0.27 (-0.74 to 0.19; A549), which fits a weaker drive and a stronger damping alike. If all drive stopped, S would go on falling
towards 0. Over up to three weeks on the ventilator it does not (-0.03 per day, -0.09 to 0.01; A547; the turning state alone: A550), so part of the
drive, or of the cells' own synchrony, remains. A547 predicted -0.25 per day from two assumptions that do not hold: 1 / lambda of 8 days (an upper
limit, see below) and cues lost at the start of ventilation (slow deaths in hospital, without a ventilator, have lost the hour as well: R 0.16).
Glucocorticoid and inflammatory states predict a sixth of the loss (A551).
**A weaker drive within organs, shown in slow deaths (2026-12-22; A554).** 95 people who died slowly, without a ventilator, have lost the time of day (R
0.18). S falls by 1.04 (0.77 to 1.31) and psi stays (-0.02, -0.25 to 0.21). g - a / 2 is 0.50 (0.26 to 0.74): damping (0) and dilution (below 0) are
excluded. In one model with the donors of intensive care these show the same (A549, one model: 0.49, 0.16 to 0.83). Which signal weakens, or why (cues,
illness, drugs), the model does not say.
**Cell level.** The organ is a population of self-sustained cell oscillators; its mean field behaves as a damped driven
oscillator: lambda = the rate at which cells dephase from one another, K = how strongly the body's cues reset them,
G = K / lambda = the synchrony the cue maintains, sigma^2 / 2 lambda = a fluctuation shared by the cells of a sample
(tissue level; A408). A rigid organ-level limit cycle is not supported: it would give one amplitude for all organs and a
phase-dominated fluctuation shrinking with K (A311: phase share 0.49; organ gains span about ninefold).
**The damped oscillator itself is not identified (2026-12-26).** A tissue without an oscillator that follows daily signals, and self-sustained cells loosely in step (up to about a third of
each cell's rhythm visible in the tissue), give the same fingerprint when the daily signal weakens; one rigid clock per tissue and cells mostly in step do not (calculation in
`results_preliminary.md`, "kinds of oscillator").
**Not identified.** lambda, K and sigma separately (only ratios); whether sigma is local cue noise or intrinsic tissue
noise. A frequency response (re-alignment time after a shift of known size, about 1 / lambda) would separate K from
lambda: similar re-alignment times in loud and quiet organs would confirm that loudness is drive (A257 gives one point:
the muscle core loop moved 4 h by day 3.5).
**Wording.** "Organs behave as damped oscillators driven by the body's rhythm", never "are". Mouse across organs
departs when the two feeding arms are pooled (b_t 0.64 with an external mouse waveform; A425: not a waveform
artefact) but within one arm reads 0.45-0.49 (ad libitum interval excludes 1, includes the baboon's 0.22; post hoc):
between drive and damping, not separated from the baboon; human evidence within organs and post-mortem.
**Damping rate (descriptive, 2026-11-28).** Re-alignment after a shift gives 1 / lambda of about one to two weeks
(mouse aorta 7.7 d after a 6 h advance, A201; human muscle core loop 8.5 d after a 12 h behaviour shift, A257 / A335):
lambda is at least about 0.1 / day. These times are upper limits of 1 / lambda, since they include the time the central clock itself needs to shift
(A257 reads the muscle clock as staying close to central time; note of 2026-12-22). Aortic classes of different loudness re-align alike, as a drive
difference predicts. Phase relaxes as in the linear model; amplitude recovers faster than linear (self-sustained cells).

## 4. Group contrasts (`Dataset.contrast`, `_core/contrast.py`)
- **Pooled host.** One anchored host over all labelled donors; per group, z, psi and V of k on that host.
  - d = c_case - c_control.
  - p: labels permuted within blocks, host fixed.
  - Interval: bootstrap within groups. Both groups at the boundary: non-estimable.
- **Common host spread (d\*).** c*_g = z2_g V0 / (z2_g V0 + 2 psi_g), with V0 the host variance over all labelled
  donors. It removes most of a sampling-window difference between groups (A18 addendum 3).
  - Also reported: the log case/control ratios of V, psi and z2.
- **Module tests:** the mean d over a family, against shared permutations.
- **Power:** MDE by binomial thinning of k's host-locked part in the case group (`power.mde`).

## 4b. The compass pipeline (`clocksync.compass`)
One call runs the stages in order; a stage that fails stops what depends on it and says what it excludes.

| stage | question | statistic | null |
|---|---|---|---|
| 1 pattern | are a compartment's clock genes organised as a clock between donors? | likelihood ratio LR' of the clock plane, offset-corrected | genes permuted over donors, and peak times shuffled over genes; the larger p, Benjamini-Hochberg over compartments |
| 2 shared time | do the anchors share one time? | gate (section 2) on the anchors; iota; the gate without each donor | shuffled pairing, shuffled peak times |
| 3 reading | how closely does each compartment keep it? | coupling, volume, own noise, offset (section 3); model-free shared time | donor bootstrap; companion gene sets |
| 4 comparison | what differs between two groups? | d*, log z2, log psi, offset (section 4); over the compartments their medians and the joint offset distance; organ order | label permutations within strata; planes of the clock genes without the clock's geometry and responsive gene sets, on the same permutations |
| 5 persons | do persons differ in a shared clock volume? | leverage of two half-hosts | persons permuted |
| 6 known times | does the reading agree with recorded times? | host phase against the clock, timed fit per compartment | times permuted |

- **Anchors.** Outside the brain every compartment except those expected to be detached; in the brain microglia and glia. Each must show a
  pattern and turn together with another anchor.
- **A call** needs the adjusted p (Holm over the declared pairs, Benjamini-Hochberg over the rest), the gene-set control, and is then read
  again under other clock shapes and without PER1, PER2 and NR1D1.
- **Gene-set control (stage 4).** Nothing is fitted on a control plane. Volume and offset: |z| above both families' 95th percentile, and a
  volume change must be carried by the covariance with the host. Own noise: its change must exceed the families' change of total variance.
  Coupling: specific when its volume or own-noise part is.
- **Several runs** are combined by `clocksync.pool`, each estimate weighted by its own permutation SD (corrected 2026-12-22; earlier pooled
  comparison estimates used another statistic's z; no published number was found to depend on them).

## 4c. Output genes: an organ's daily programme and its two parts (`paper/common/gene_link.py`, A612 to A616, 2026-12-25)
Which genes go with the clock, how strongly and when, and how much of that another context keeps. Not in `clocksync`.
- **Model.** log expression of a gene = beta . h + rest; h = clock state (2 axes) of the donor's *other* organs, or of the sample itself where a person gives one organ (cohorts), its error taken out. Design and 10 main axes of expression are removed from genes and state alike. Clock, clock-like and responsive genes are never outputs.
- **Programme.** Genes at p < 0.003 with weight beta / variance, learned in four fifths of the donors and read as one score per sample in the last fifth, or in another context. No donor is read with what it taught: no link reads 0, and choosing genes costs nothing. (A sum over all genes drowns in genes that move together.)
- **Two parts.** Common: mean programme of the other organs, one vote each, turned to the hour of this organ. Own: the rest.
- **Reading a context.** k_common, k_own: slope of the scores on the context's own clock state over the slope in the yardstick (sudden deaths), on the same genes and free of the main axes of both. 1 = kept whole, 0 = gone. Cases and controls are solved together, because removing design and axes from both at once carries a part of each arm's state into the other.
- **Errors.** Persons of the context resampled; the yardstick learned again, genes chosen again, without each of 20 groups of donors (holding the genes gives errors up to half too small); three splits into fifths averaged; centred intervals.
- **Specificity.** 172 other programmes of the same organs (processes, targets of factors that are not of the clock) through the same code; random genes share no state and cannot be read.
- **Is it time?** Programmes read this way are those by the hour of death (alikeness 0.97 and 0.98, H612.1). Not testable where hours mean nothing (intensive care).
- **Two clocks at once** (`A616_own_part_companions/scripts/two_clocks.py`). Scores of one sample on its own clock and on that of the person's other sample, together. Intervals only: exchanging the other clocks between persons is not a valid test (8 to 26 % false calls at 5 %).
- **More than two arms** (`A617_treatment_own_part/scripts/a617.py: terms`, e.g. before and after x two outcomes): the same equations, equal to those for two arms to 1e-6. Trials are pooled in one fit; how a change splits between the two parts can hang on that pooling (A617: +0.25 or +0.52 for the same patients, both ways sound on planted programmes), so show the fit within trials beside it.
- **In single cells** (`paper/exploratory/A626_cells_of_the_day/scripts/link.py`, 2026-12-27). Genes that one kind of cell makes, read inside it on the clock state of the donor's *other* cell types; 1 = the rhythm of the bulk. **Exchanging donors is exact for chance and blind to whatever moves the clock genes and the outputs of a whole atlas together:** one breast atlas gave evidence of 5 to 9 errors on the wrong side with a clock that passes every check. So an atlas counts as one observation (random effects), and a call from one or two atlases is a lead. Recorded hours do not have this weakness.
- **Limits.** Real parts only: a part kept at another hour reads as lost (`A616_own_part_companions/output/turned.csv` shows both). Without removing main axes the cohorts are too noisy to read.

## 4d. Strength of the clock between two groups of persons (`paper/exploratory/A618_room_for_repair/scripts/a618.py`, 2026-12-25)
For cohorts with one tissue per person and no hours. Not in `clocksync`.
- **Reading.** Variance between persons that the 14 clock genes share on the clock's plane, reading noise out; strength = root of cases / controls. Age, sex and strata out of the expression, arms balanced on them by overlap weights.
- **Pooling.** Ratio of sums over cohorts, each on the scale of its whole clock state. No cohort is dropped for a weak clock: a disease that quiets the clock would drop its own cohorts.
- **Excess.** Minus what 200 expression-matched gene sets share in the same arm, 10 main axes of expression (cell mix) removed. Chosen among four readings on clocks of known strength planted in the same cohorts (error at most 0.02); finds the loss of slow deaths in GTEx (0.69) in 100 of 100 draws of 32 + 20 donors.
- **p values** need many matched sets: with 200 of them no test over 36 diseases can pass.
- **Errors of classes:** use 4e. A618 counted the persons' noise twice with five cohorts or more, and left out the spread between cohorts with fewer.
- **Limits.** Strength and the spread of the persons' hours are not told apart. Controls from organ donors hide a loss. More variable clock genes (inflamed skin) read as strength: check through the outputs (`posthoc.py`).

## 4e. Size of the rhythm that clock genes and outputs share (`paper/common/learned_outputs.py`, `paper/exploratory/A619_sharper_reading/scripts/kept.py`, 2026-12-25)
The reading to use for a disease in several cohorts without hours; replaces strength plus outputs as two separate axes. Not in `clocksync`.
- **Outputs.** One score per sample: ridge regression of the clock state of a donor's *other* organs on an organ's genes (GTEx, sudden deaths, 23 tissues in one fit, penalty 1 = mean eigenvalue). Clock, clock-like and responsive genes and all within 200 kb of a clock-like gene are left out. No patient cohort is learned from. The large penalty is what lets the weights pass to biopsies: 0.01 fits donors better and biopsies worse.
- **Size** = root of P case / P control, P = Re E[y x*] (x: clock state, y: score), 10 main axes of expression out, states centred within arm and stratum. The geometric mean of what is left of both amplitudes; it also falls when outputs follow their clock less closely. Variance that disease adds to one of the two does not enter.
- **Model.** Cohorts ~ N(disease, tau), diseases ~ mean + omega t(4); grid, no sampler. Verdicts use the disease's own cohorts only (likelihood limits), with tau learned from all diseases, so one cohort never stands for a disease without the spread between cohorts. Values drawn towards the other diseases are shown, never used as evidence.
- **Variance** of a moment belongs to the size that is assumed, not to the one observed: else a quiet clock looks certain. Added to it: how much more matched gene sets in place of the clock change between the arms than sampling explains (what cell mix does; exchanged labels cannot show it).
- **Calibration.** Losses planted under exchanged labels; limits widened by the factor (1.16) that keeps false verdicts at 5 %. A known loss (slow deaths, 0.66) is found in 40 of 40 draws.
- **Limits.** No sharper than the clock genes alone: the number of persons decides. Size and the spread of the persons' hours are not told apart.
- **A changed level is not a smaller size (A622).** Over the 120 cohorts the size is the same where clock genes change most and where they do not change (1.05 [0.95, 1.22]); this holds for BMAL1 alone too. Two hours between the biopsies of patients and of comparison people move clock genes by about half the change seen in a typical cohort.
- **How much of a loss shows (2026-12-26).** In working hours 0.64 of what the size holds follows the person's own body time (median of 13 organs, 0.50 to 0.79). If only that is lost, 30 % reads as 0.82 and a halving as 0.72: kept^2 = 1 - (1 - L^2) / 0.64, so a limit L of 0.80 is 0.66 of the daily rhythm and 0.70 is 0.45. Real severe losses show more. Give limits both ways, or against slow deaths (0.66) and intensive care (0.55), which are read on the same scale.
- **People needed** (`exploratory/scouts_2026-12-26/scripts/design.py`): one biopsy each at unknown hours finds a halved rhythm with 47 to 124 people per group (35 to 79 pairs of diseased and own healthy tissue), a loss of 30 % with 104 to 249 (67 to 160 pairs). A recorded hour hardly changes this; biopsies spread over day and night do.
- **More people or more organs (2026-12-28, `exploratory/A628_louder_organs/scripts/people_or_organs.py`, `exploratory/scouts_2026-12-28`).** For a question across organs (A628), people are 52 to 64 % of the human uncertainty: unlimited donors would narrow the interval by about a third, then only organs help. Untimed biopsies and atlases hold one organ per person, so they cannot rank organs by the strength of their clock; they can rank the cell types of one organ.
- **Cell types of one organ against each other (A631, `exploratory/A631_cells_inside_organs/scripts/inside.py`).** A mean of a person's other cell types changes its unit with the one left out, which fakes a link between a cell type's clock and its genes: use a factor score, with one sum of squares for all cell types. Read daily genes above level-matched genes that are daily nowhere, and repeat all of it with sets of genes in place of the clock: 20 of 99 such sets gave a "link" at p 0.02.
- **Two parts in one fit (A632, `exploratory/A632_organ_or_cell/scripts/{cells632,fit632}.py`).** Exchanging donors tests "no link at all". It is no test, and no error, for one part of a rhythm beside another that is there: with organs that differ, the true scatter was 4 to 7 times the one stated. Plant organs and atlases that differ before trusting a pooled fit, fit each organ on its own and average, and leave donors out on both sides. Slopes in a held-out fifth of the donors: divide by the spread of the states of all donors (`Panel.split`), not of the fifth (in colon this made them about 6 times too large).

## 5. Covariates of coupling (`Dataset.covariate`, `_core/covariate.py`, A19)
- **Model.** beta = a_g + b x + M(z) f + M(w) x f + e, with e ~ N(0, (psi e^{gamma x} + |z + w x|^2 s_u) I + V),
  where s_u = tr S_u / 2.
  - Fitted by ML: GLS profiled over (log psi, gamma).
- **Estimands:**
  - locked amplitude Re(w/z);
  - phase drift Im(w/z) x 24 / 2pi, in h per unit x;
  - own noise gamma;
  - coupling slope.
- **Inference.**
  - Wald statistics against a null simulated at each compartment's design (no effect).
  - Bias correction: minus the median under that null.
  - Per-compartment design check: recovery of planted effects within 25 %.
- **Validation.** GTEx (timed): the untimed slopes rank tissues like the timed ones and are compressed about x0.4.

## 6. Between cells (`cells/vonmises.py`, `desync/common/cell_split.py`, A18 part 2)
**Scope in the paper (user, 2026-11-04, Q23):** only D, only in malignant cells (WP0 item 2; about 4.3 clock UMI per
cell, where D separates coherent from scrambled gene phases: 4.70 vs 0.42 in the calibrated simulation). The healthy-atlas
lambda and R (A18 part 2) are dropped: their per-cell files had ARNTL = 0 (integrity note 2026-11-04) and the readout was
inconclusive (A144 part 2). Resolution depends on clock UMI per cell; eligibility below stays as the minimum.
- **D.** Within-sample in-plane dispersion from fraction-scale cross-gene moments, per donor x compartment (>= 100
  cells), minus a permuted-acrophase null. It needs no time and no host.
- **Coherent amplitude.** rho^2 = c S / (1 - R_W^2), from the anchored coupling, the between-donor clock-plane
  variance S and the sampling-window synchrony R_W.
- **lambda and R.** The per-cell amplitude lambda and the synchrony R solve lambda R = rho with the von Mises
  dispersion model. They rest on Assumption W (V11).
- **Eligibility:** >= 20 groups, median clock UMI per cell >= 2, D above its null.

## 7. Validations (where to find them, all in the archived /home/maxine/Documents/paychere/scCircadianCancer)
| check | result | location |
|---|---|---|
| GTEx hidden times (V2) and benchmark against COFE, CYCLOPS 2.0, CHIRAL, TimeTeller | only sccc recovers between-tissue offsets untimed | `paper/code/fig1_method/` |
| Mouse colon (regenerating, day 17 after DSS), known ZT (V1); heart AM/PM (V3); spike-ins in biopsies (V5) | pass | `docs/RESULTS_preliminary.md` |
| A17 acceptance (identity, coverage, boundary, power) | pass, except coverage 0.88 at c = 0.9 | `outputs/v12_anchored/` |
| Cell-type coupling against timed truth (V13: regenerating mouse colon, skin; A21: undamaged vs regenerating colon) | anchored and corrected estimators track truth; the old free estimator overestimates | `outputs/v13_celltype_truth/` |
| ORPHEUS estimator under subject-phase error (V14) | bias only at low dispersion | `outputs/v14_orpheus_bias/` |
| Age model (A19 validations 1-3) | see the A19 note | `desync/20_age/output/` |
| Internal collection window (A25: V25.1-V25.4) and per-patient internal time against recorded resection time (V25.5, breast GSE233242, post hoc) | V25.2 passes, V25.3 fails; V25.5: patient order Spearman 0.56, median error 1.1 h with the hospital prior (curvature flip wrong in this 7 h, 2-compartment design) | `desync/common_output/a25_*`, `desync/validation/` |
| Untimed per-gene rhythms against GTEx (A27 part 1, post hoc): bulk, degraded towards atlas conditions, single-cell atlases | bulk: untimed >= timed oracle (atlas-like R 0.57 vs 0.40); single-cell atlases fail for non-clock genes (~12-15 h offset, cause open); clock-plane genes align | `desync/validation/gonogo/` |
| Ventilator cases and glucocorticoids (A27 part 2, post hoc); host without PER1 | internal clock decoupled from time of death (host and CHIRAL DIP agree); clock outputs keep their rhythm; sustained GC moves the core clock; surgical GC only induces PER1; A25 and V25.5 unchanged without PER1 | `desync/validation/glucocorticoid/` |
| Same-time variance ratio against timed amplitude ratio (V52, 572 GTEx tissue pairs) | Spearman 0.94 (0.91 at 08-18 h, 92 % sign agreement), attenuated (slope 0.64-0.68) | `desync/validation/paired_damping/` |
| Extended clock waveform (A28): 14 clock genes + tissue-stable clock targets, selection/evaluation split of GTEx | fails: single-sample error -2.5 % (CI includes 0), no harm; error is donor-level, not measurement noise; 14-gene waveform stands. D10 (exploratory): atlases predict the phase of internal-time follower genes (R 0.28-0.52) but not of other rhythmic genes | `desync/validation/extended_clock/` |
| Bulk clock from cell types (A29) | fails (Spearman 0.17); misalignment loss <= 0.13 | `desync/validation/bulk_clock/` |
| Atlas antiphase by gene class (A30) | fasting/feeding hypothesis rejected twice; antiphase is a concentrated axis | `desync/validation/antiphase/` |
| Per-cell-type gene phases vs true ZT, mouse colon (A31) | pass: R 0.98-0.99, all classes | `desync/validation/celltype_truth/` |
| New Census atlases and donor subsampling (A31b, A39) | followers do not replicate; lung HLCA (200 donors) predicts GTEx gene rhythms (R 0.56); needs ~200 donors | `desync/validation/gonogo_new/` |
| Blood composition control and blood's own clock (A32, A35) | GTEx blood uninformative; living blood clock weak (rho 0.31), ARNTL/RORA compositional | `desync/validation/blood_composition/`, `desync/validation/blood_clock/` |
| Ventilated donors by tissue (A33) | liver, pancreas, muscle decouple most; not a food-entrained class effect | `desync/validation/ventilator_tissues/` |
| Baboon multi-tissue (A36) | untimed ordering 0.4 h, tissue offsets 0.5 h; cross-species untestable | `desync/validation/baboon/` |
| Baboon in working-hours windows (A40) | 8 h windows: ordering perfect, direction 11/12; tissue offsets r 0.52 (1.2 h); centre needs species frame | `desync/validation/baboon/` |
| Species-specific vs human reference (A41) | baboon reference no better out of sample (offset r change -0.01; direction 12/12 vs 11/12); sheep results unchanged | `desync/validation/baboon/` |
| Cross-species messages 2 and 3 (A42) | brain couples less to the periphery in sheep and baboon; sheep brain host partly separate (r* 0.63); tissue ranks not conserved | `desync/validation/cross_species/` |
| Living human skin, epidermis vs dermis (A37) | untimed offset -1.6 vs timed -2.2 h; per-sample rho 0.505 | `desync/validation/skin_paired/` |
| MASLD hepatocyte coupling (A38) | 0.68 -> 0.54, n.s. (MDE 0.45) | `desync/validation/masld/` |
| Farm-animal GTEx (A34) | sheep gate passes (343 animals, 45 tissues); tissue phase order not conserved with human (r -0.19) | `desync/validation/farm_gtex/` |
| Gene-specific partial shifts in one compartment (A205; Saini 2013 pattern, loop genes +6 h, others +12 h) | gate passes (100 %); offset not bounded by the gene shifts (12.9-14.3 h); incoherence lowers c and abs(z): a lower amplitude does not separate a damped from an internally incoherent clock | `paper/exploratory/A205_partial_shift_gate/output/` |
| Shift common to the clock genes of a sample (2026-11-10; simulation, 200 data sets per scenario) | without a clock, a common shift of sd 0.2 passes the permutation test of the unsigned coherence R in 0.625 (n 10) and 1.000 (n 40) of the data sets; the signed coherence with a per-sample offset fitted out (`decompose.signed_coherence`) passes in 0.050 and 0.035 and detects a clock in 1.000 at every shift (R: 0.690 at n 10). Earlier L1 results use R (PI question Q31) | `paper/exploratory/scouts_2026-11-10/feasibility_fetal/` (`shift_artefact.csv`) |
| Stage 1 statistic: signed C vs marginal likelihood ratio, per-gene and acrophase nulls (A500, 2026-12-15; simulation, 200 data sets per cell, n 10-70) | both calibrated (largest false-positive rate C 0.070, LR 0.040); LR no less specific (non-clock axis: C up to 0.100, LR up to 0.060); mean power equal (0.674 vs 0.677). LR is stronger in hospital hours and weaker with a common shift. C kept | `paper/exploratory/A500_pattern_likelihood/output/` |
| Stage 1 likelihood ratio with each sample's offset removed before whitening and permutation (A501, 2026-12-16; same design, new data) | calibrated (largest false-positive rate 0.055, C 0.060); no less specific (largest excess over C 0.030); more powerful than C (mean 0.708 vs 0.669, higher in 22 of 28 cells, sign p 2.9e-6), shift loss recovered. Needs both nulls (per-gene null alone up to 0.175). Adopted as the compass stage-1 statistic (A510) | `paper/exploratory/A501_pattern_likelihood_offset/output/` |
| Stage 1 switched from signed C to LR' (A510, 2026-12-18; user decision after A500-A502; audit on the A478 data, 666 compartments in 75 runs) | LR' is the only stage-1 statistic of `clocksync.compass` (p = max of per-gene and acrophase nulls, BH over compartments); C leaves compass outputs (`decompose.signed_coherence` stays standalone). 32 calls flip (15 C only, 17 LR' only); anchor set changes in 7 runs (need rerun, not rerun); one detached call changes (p53b STAD malignant, p 0.049) | `paper/exploratory/A510_stage1_lr/output/` |
| Size of the clock a negative excludes (A240; adult material at the fetal designs of A237-A239, clock-plane state scaled by a, `simulate.scale_clock`; 200 subsamples per readout) | smallest a detected in >= 0.8 of the cohorts: 0.75 in 11 readouts, 1.0 in 10; at a = 0.5 the pass rate is 0.000-0.745 (median 0.200), at 0.35 at most 0.110, at a = 0: 0.000. Conservative by construction (the scaling removes the non-clock variation of the plane too). Adult deaths restricted to 08-14 h or 08-12 h: pass rates 0.865-1.000, as at 08-18 h | `paper/exploratory/A240_fetal_amplitude/` (`bound.csv`, `curve.csv`) |
| Person-specific deviation of a compartment from its host, in hours (`clocksync.deviation`, A259; 2026-11-15) | kappa = var(deviation) / clock variance from cross-moments only: disjoint halves of the clock genes (independent measurement noise) and two host composites; sigma = (12 / pi) sqrt(kappa) h, amplitude counted as phase (upper bound); pair mode for two-tissue designs. Simulation: unbiased; detects 1.0 h in 0.85 of data sets (200 donors, clock amplitude 1); the bound needs a strong clock (median upper bound 0.70 h at amplitude 1, 1.72 h at 0.5, no deviation); a non-clock program shared by a donor's tissues inflates kappa | `paper/exploratory/A259_tissue_deviation/output/power/summary.csv` |
| Untimed per-gene readers against timed truth in mouse liver with and without its clock (A260; 2026-11-15) | knockout host loading separates systemic from local genes, AUC 0.997; knockout / control untimed amplitude ratio vs timed Spearman 0.870 (AUC 0.937); feeding shift on the lung frame circular r 0.869 (572 genes); a coupled liver has no readable deviation (kappa 0.001) | `paper/exploratory/A260_mouse_calibration/output/tests.csv` |
| Anchor-free pairwise cell-type test calibrated under placebo (A276-A278, A283; 2026-11-17) | q95 rule against companions anti-conservative (rates 0.06-0.15: clock-plane states more isotropic); the clock's percentile among 200 companions read against its own 5000-draw placebo distribution is calibrated (split-half rates 0.031-0.063); all five A272/A274 verdicts unchanged | `paper/exploratory/A276_pairwise_calibration/output/a283/` |

## 8. Not identified, not implemented
- **Not identified without times:** absolute amplitude and phase, the host's own ageing, and per-gene waveforms.
- **Not implemented:** composition standardisation within a class.

## 9. Implementation details stated by the code (added 2026-10-17, from the STAR Methods check)
- Poisson covariance uses counts floored at 0.5 (as the projection), not raw 1/count.
- Host spread V is computed from host means centred within strata.
- Relative amplitude and offset come from the full anchored host; an anchor's coupling uses its leave-one-out host.
- Boundary: psi <= 1e-7; the test-inversion grid includes c = 1.0.
- Coherent amplitude uses the host-locked variance |z|^2 V from the anchored regression (equal to c S / (1 - R_W^2)
  under the model, not numerically).
- Per-cell dispersion null: 10 permuted-acrophase planes; "D above its null" is a point comparison, not a test.
- Covariate model: the package accepts >= 10 rows; the A19 rule of >= 30 donors is enforced by the drivers.
- Developmental series (A237-A239, `paper/common/development.py`): log fractions are residualised gene by gene within
  a compartment on an age polynomial, sex and assay before L1 or the gate; pseudo-clock sets receive the same
  adjustment; L1 used the signed coherence (compass stage 1 is LR' since A510); the gate is compared with pseudo sets on `Gate.pairing_z` (shared
  clock-plane covariance standardised by its pairing null). Cohorts from different laboratories are pooled (A242) with a
  cohort indicator in the adjustment and per-gene permutations within cohort (`coherence(strata=)`), companions among
  the genes present in every cohort; where no age is recorded, principal components of the non-clock genes stand for
  it (`development.surrogates`). Adult calibration at the A242 designs: false-positive rate 0.035-0.075 (nominal
  0.05 inside every CI), as with permutations across all individuals (0.040-0.080).
- `Dataset` warns when permutations or bootstraps are below the paper settings (`clocksync.config.PAPER`); compass has its own
  counts per mode (`clocksync.compass.SETTINGS`).
- Unspliced (pre-mRNA) counts from the Jed bulk deliveries (2026-11-22, A342 / A343 and the per-gene check in
  `results_preliminary.md`): use `counts_intron_direct` (reads entirely inside intron-only regions, every gene's exons
  removed, 10 bp trimmed) as the primary unspliced count. `counts_intron` (gene body minus exon, clipped at 0) loses
  genes whose body overlaps another gene, because featureCounts without `-O` drops overlap reads at gene-body level
  only: in unstranded libraries CLOCK and PER2 are 0 and PER3 and RORA a few per cent of the direct count (GSE326530),
  reduced in mixed libraries (GSE320593). In stranded deliveries the two agree for clock genes (direct / subtraction
  0.5-2). Check strandedness (`qc.tsv`, `strand_used`) before using `counts_intron`; amendments registered before
  2026-11-22 keep their registered definition as primary.
- Loudness versus daily amplitude (2026-11-23, A342 / A344). A clock-plane variance ratio (`paired.log_var_ratio`, the
  `paired()` r, the A315 W ratio, the A254 r) measures loudness: all in-plane variance after the Poisson correction,
  i.e. the daily rhythm plus person-to-person phase spread plus non-shared scatter. It equals the daily-amplitude
  ratio only if the non-daily parts scale alike. In timed skin (two sites, same persons) the untimed log ratio was
  -0.25 against a timed +0.09 (difference -0.34, 90 % -0.73 to 0.00), on every time subset. Write such results as
  loudness, not amplitude. The host-referenced |z|^2 and c (anchored host, non-shared scatter in psi) and the A304 gain
  slope (scatter of the case excluded, normal reliability cancelling in contrasts) are the amplitude-type readouts.
  Against timed truth in GTEx (time of death): host-referenced relative amplitudes of 40 tissues from 08-18 h deaths
  correlate with the timed amplitudes at 0.976 (log2 Pearson; A123 H123.2), and same-time variance ratios track timed
  amplitude ratios over 572 tissue pairs (V52: Spearman 0.94, 0.91 at 08-18 h, 92 % sign agreement) but attenuated
  (slope 0.64-0.68). Loudness ratios are therefore reliable in rank and sign and conservative in size; the sign can flip
  when the true ratio is near 1, as for the two skin sites (timed ratio +0.09, interval spanning 0). No group contrast
  (e.g. ventilated vs fast) has a timed benchmark in GTEx: ventilated donors lose agreement with time of death (host
  vs recorded time 0.14 vs 0.63); the mouse knockout contrast (A260 V260.2) gives untimed vs timed log amplitude ratios
  Spearman 0.870 over 1,545 genes.
