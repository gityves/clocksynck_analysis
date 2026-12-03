# Waveform shape in clocksync: test it, do not estimate it (design memo, 2026-12-03)

Brief: `prompts/waveform_shape_2026-12-03.md`. Synthetic feasibility checks only: no new statistic was computed on real
data. Real data enter only as shipped aggregates (GTEx tissue waveforms) and existing A459 outputs (per-tissue z, w and
benchmark bias). Scripts and outputs: `exploratory/waveform_shape_memo_2026-12-03/{scripts,output}`.

> **Erratum (2026-12-03, after A461 and A462).** Proposal 1 failed its validation on GTEx (A461): E4 and its off-plane
> block flag most real tissues, elliptic or not (flag rate 0.66 in conformal tissues, AUC 0.53), because real tissues
> depart from the template off the clock plane almost everywhere. The synthetic power in §2 does not transfer; E4 is not
> a shape flag. The bracket (§3) stays the only tool. The Q4 donor-subset candidate (§5) is rejected (A462): the
> brain-late gap persists on shared donors and sits in clocksync's free-host reading.
> **Q4 explained (2026-12-03, exploratory, `READOUT_CONSISTENCY_2026-12-03.md`):** untimed offsets are compressed
> towards the body's time (kappa 0.85 whole day, 0.76 under 08-18 h, after removing truth-noise dilution) on every
> host. The brain gap and the A459 anti-correlation are this compression, plus noise in the timed truth.

## Bottom line
- **Keep the fixed waveform and stop trying to estimate the shape.** On a hospital-hours arc a compartment's conformal
  loading z and anti-conformal part w are separated only by the arc's curvature. Any estimator that frees the shape pays
  at least 1/(1-|rho|^2) in variance on the offset itself: 2.5x at the timed 08-18 h |rho| of 0.78. This is why A139, A458
  and A460 lost, and it is the sentence Methods needs to explain why the waveform is fixed.
- **What is missing is an adopted check, not a correction.** clocksync already has one: E4 (`Dataset.gene_loadings`).
  - In synthetic 08-18 h data, read on clocksync's own host, its false-positive rate is 0.02-0.09.
  - At n 80 it detects the shapes that move offsets by 0.4-1 h (brain, testis, muscle, adrenal profiles) with power
    0.84-1.00.
  - Proposal 1: validate and adopt E4 as the shape flag, with its off-plane block as an exact-null option and a bound.
- **The flag cannot correct.** No untimed statistic predicts w. Where no timed reference exists, the bracket is the honest
  answer. Proposal 2: the A460 stress test and tipping point, packaged as a clocksync sensitivity and run when E4 flags.
- **Q3, one-step likelihood:** a dead end for this paper.
- **Q4:** the whole-day anomaly of A459 is not a waveform effect.
  - Synthetic data built from the A459 ellipses give the observed size of the per-tissue error from sampling noise alone.
  - H459.1 had little power.
  - One feature is not reproduced: brain regions read about 0.6 h later than their timed truth, relative to the other
    tissues, in every benchmark cell. The leading candidate is a donor-subset effect in the truth; one registered check
    decides.

## 1. Why flexible shapes lose (the limit behind Q1-Q3)
- **The arc gives one number per compartment.** On an arc centred at phi0 the host moves along the tangent t. Its only
  spread across the arc is the arc's curvature:
  - at constant amplitude over 10 h, radial/tangential variance is 0.13, so |rho| = 0.78;
  - a compartment's state z f + w conj(f) is then seen only through its tangent image z t + w conj(t): one complex number
    for two.
- **Separating z from w costs at least 2.5x.** The radial image carries about 1/8 of the tangent's variance, so
  var(z_hat) is inflated by 1/(1-|rho|^2) = 2.5.
- **Higher moments add nothing.** On an arc the curvature is the radial spread.
- **Donor amplitude spread helps less than it seems.** It lowers |rho|, but host noise and in-plane non-clock factors
  (A456) also supply radial spread, and they bias the free map instead of informing it:
  - A460 recovered shapes with slope 0.57;
  - in synthetic data the in-plane F-test of w = 0 rejects a correct shape in 0.04-0.16 of replicates on clocksync's host
    and 0.10-0.46 on an averaged host (`sim_e4_all.csv`, `sim_offplane.csv`).
- **Break-even.** The free map beats the fixed template in mean squared error only when e = |w|/|z| exceeds
  SE_offset x sqrt(2 / (1-|rho|^2)), and only if it is unbiased.
  - At the benchmark's window n 80 (clocksync median |offset error| 0.285 h, so SE about 0.42 h) that threshold is
    e about 0.25.
  - Peripheral tissues sit at e 0.05 (median over 45 GTEx profiles, `profile_geometry.csv`).
  - V460.2 shows the same trade-off on GTEx: elliptic tissues 0.326 vs 0.387 h, the others 0.357 vs 0.346 h.
- **What the fixed-waveform offset estimates.** Under hospital hours it is the phase relation along the sampled hours;
  the shape question is only how far that can sit from the 24-h relation.

## 2. Proposal 1: adopt E4 as the shape flag (Q1)
- **The check exists but was never adopted.**
  - E4 tests "one conserved waveform fits every gene": each gene's loading on the host is free (2-D) against the
    conserved prediction; weighted likelihood ratio, with a residual-permutation null.
  - A139 found it nearly calibrated (false flags 0.06, upper bound 0.115) and fully powered for 6 h single-gene shifts,
    and left its adoption to a registered check.
- **What an arc identifies.**
  - Of E4's 26 df, the identified block is the 11 off-plane gene directions x the host's major axis.
  - Real shape changes put most of their energy there. Across 45 GTEx tissue profiles, the off-plane fraction along the
    08-18 h tangent correlates with e (r 0.83); the median off-plane/e ratio is 1.48; no profile has e > 2.1 x off-plane
    (`profile_geometry.csv`).
  - The block's null is exact: if the target follows the template up to z, its off-plane coordinates carry no host
    signal whatever the host noise.
  - Its statistic: regress the 11 off-plane coordinates on the host's major-axis coordinate and compute Hotelling's T^2,
    referred to F(11, n - 12).
- **Synthetic comparison.** 08-18 h with 1 h jitter; three anchors; 100 replicates per cell (`sim_e4_all.csv`).
  - Target loadings are a GTEx tissue profile scaled to a conformal projection of 1; target coupling 0.6.
  - Host anchors at coupling 0.8, or 0.5 in the last column.
  - The offset bias column is from `sim_offplane.csv` (range over its nine designs).

| target profile | e | fixed-waveform offset bias (h) | E4, n 40 / 80 | off-plane block, n 40 / 80 | E4 / off-plane, n 80, anchors 0.5 |
|---|---|---|---|---|---|
| global (false positives) | 0 | 0 | 0.06 / 0.04 | 0.04 / 0.05 | 0.07 / 0.04 |
| liver | 0.04 | -0.01 to +0.14 | 0.16 / 0.27 | 0.16 / 0.30 | 0.23 / 0.23 |
| skin, sun-exposed | 0.02 | -0.12 to +0.07 | 0.49 / 0.84 | 0.61 / 0.94 | 0.79 / 0.94 |
| lung | 0.11 | -0.20 to -0.09 | 0.32 / 0.75 | 0.40 / 0.86 | 0.69 / 0.79 |
| muscle, skeletal | 0.21 | +0.41 to +0.65 | 0.54 / 0.92 | 0.45 / 0.84 | 0.82 / 0.82 |
| adrenal | 0.25 | -0.53 to -0.36 | 0.40 / 0.84 | 0.38 / 0.81 | 0.67 / 0.73 |
| brain, frontal cortex | 0.27 | -0.59 to -0.49 | 0.99 / 1.00 | 0.97 / 1.00 | 1.00 / 1.00 |
| testis | 0.47 | -0.97 to -0.75 | 0.88 / 1.00 | 0.71 / 1.00 | 0.99 / 0.98 |

- **What the table says.**
  - False positives over all host cells: E4 0.02-0.09, off-plane block 0.02-0.05.
  - At target coupling 0.3 (n 80), E4 / off-plane power falls to 0.46 / 0.71 (frontal cortex), 0.32 / 0.26 (testis) and
    0.14 / 0.16 (muscle).
  - E4 is stronger where a shape is in-plane heavy (testis, muscle); the block where it is off-plane heavy (skin, lung,
    low coupling).
- **Recommendation.**
  - E4 is the flag: existing public API, nothing new to maintain.
  - The off-plane block is an option of `gene_loadings` (exact null), for small or noisy hosts and for the bound.
- **Output: a flag and a worst-case bound.** The bound is offset bias <= 2.1 x off-plane fraction x |rho| rad, at the
  timed |rho| 0.78. It is loose: 1.5-5x the simulated bias of the elliptic profiles above, more for skin- and lung-like
  ones. It serves to say when shape cannot matter.
- **It does not correct.** Predicting w from the off-plane loading explains 16-24 % of w (ridge, leave-one-tissue-out
  over 45 profiles). On peripheral profiles it would add error: median |w| 0.049 against a prediction error of
  0.072-0.100 (`predict_w_loo.csv`).
- **Confounds.**
  - A shared non-clock factor that loads the host and the target also flags. Run the flag on expression-matched
    companions (`pseudo_waveforms`): a shape flag is one the companions do not share.
  - Skin-like profiles flag with no in-plane consequence, which is conservative.
- **Sample size.**
  - Brain- and testis-like shapes: n >= 40 at coupling >= 0.6.
  - Muscle- and adrenal-like shapes: n about 80.
  - Near-conformal peripheral shapes are rarely detected, and their bias stays <= 0.2 h.
- **Validation (to register).** GTEx 08-18 h benchmark draws (figure 1 harness, 40 tissues, n 80), E4 and the block side
  by side:
  - (a) AUC for the 8 A459 tissues at q < 0.05 against the other 32;
  - (b) false-flag rate on the 20 tissues with e_c <= 0.10;
  - (c) coverage of clocksync's per-tissue window offset error by the bound.

  Mouse colon cell types (A31) and baboon tissues should pass.
- **First applications (to register after validation).** They answer the A460 question from the data instead of from a
  bracket:
  - psoriatic lesions on paired non-lesional skin (A347, 465 pairs, stratified by series);
  - cancer cells on the stromal host (A441 units).

## 3. Proposal 2: the bracket as the standard sensitivity (Q2)
- **What.** Re-read the compartment with each plausible amplitude profile and report the range of the estimand, with the
  analytic tipping point r* = sin(|delta| W) / |rho| at the timed |rho|.
  - Plausible profiles: the peripheral GTEx entries and the mouse, shape-normalised.
  - Brain, testis and blood are reported descriptively; 14 genes decide (A460 stage 3).
- **When.**
  - E4 flags the compartment.
  - An offset claim compares compartments of different classes under hospital hours.
  - The compartment has no timed reference and E4 lacks power (small n, low coupling).

  Within-class contrasts need it less: a shared shape cannot create a paired offset.
- **Cost.** None in variance (it is a range, not an estimator); seconds per profile.
- **CNS.** The 'Brain' group template takes brain regions from e 0.09-0.31 to 0.05-0.21. It belongs in the bracket for
  CNS compartments, not as a default: under it, peripheral tissues reach a median e of 0.35 (`brain_template.csv`).
- **Code.** `clocksync.sensitivity.shape_bracket(dataset, target, profiles="peripheral")`, ported from `a460.py`.

## 4. Not recommended
- **One-step likelihood (Q3).**
  - A458: offsets worse (+0.36 h at window n 80), three orders of magnitude slower, and the absolute arc is absorbed by
    per-gene baselines. Its amplitude gain (0.07 log2) is on a secondary estimand.
  - The reduced form, likelihood weights inside the projection, amounts to replacing the 0.05 variance floor by the
    shipped per-gene residual variances (`gtex().sd`, SD 0.22-0.55). That changes every projection and the gate. Worth a
    registered benchmark only if a relative-amplitude claim needs it.
- **Hierarchical shrinkage of w toward GTEx shapes.** No untimed statistic predicts w (§2), so the prior would only pull
  every compartment toward the GTEx mean shape.
- **Pooling two windows.**
  - Two tangents 3-6 h apart identify z and w, but that needs cohorts that share a compartment, plus a conformal reference
    to align their host frames.
  - The only around-the-clock source is GTEx, where the fixed waveform's bias is already small (|rho| about 0.1).
- **Per-compartment waveforms as default.** Excluded (A41; per-organ errors low).

## 5. Q4: the whole-day anti-correlation of A459
**Synthetic replication** (`sim_q4.py`, `post_q4.py`):
- 40 tissues with the A459 timed z and w;
- own noise derived from the A459 F statistics, and a shared donor deviation from clock time (SD 2 h);
- brain regions observed only on a 170-donor subset;
- the benchmark's fit (every tissue an anchor, n 80 draws);
- 6 populations x 3 draws per design; truth = the generating z.

| | synthetic, mean +- SD over populations | GTEx (A459) |
|---|---|---|
| SD of per-tissue error, whole day (h) | 0.58 +- 0.15 | 0.48 |
| r(error, first-order prediction), window | +0.27 +- 0.33 | -0.26 |
| r(error, first-order prediction), whole day | +0.15 +- 0.35 | -0.74 |
| brain regions minus other tissues, whole day (h) | -0.12 +- 0.13 | +0.57 (n 80), +0.59 (n 40) |
| brain regions minus other tissues, window (h) | -0.29 +- 0.34 | +0.70 (n 80), +0.72 (n 40) |

- **The size of the whole-day error is sampling noise.** In synthetic data the systematic part (SD 0.18 h over six
  populations) is below the 0.24 h that noise alone leaves (`q4_base_summary.csv`). No estimator mechanism is needed.
- **H459.1 was underpowered.** With the ellipse bias planted exactly, the per-tissue correlation is +0.27 +- 0.33 under
  hospital hours, so its FAIL says nothing about the ellipse model. Its permutation p also treats 39 tissues as
  exchangeable, while 13 brain regions share donors and a shape.
- **Not reproduced: brain regions read later in clocksync than in the timed truth.** The lag is +0.57 to +0.72 h relative
  to the other tissues; the ellipse model gives the opposite sign. It is the same in all four benchmark cells, which share
  the truth and the donor population but not the draws (`q4_observed_groups.csv`). Without brain, testis and blood, the
  remaining 24 tissues still give r -0.51 to -0.58.
- **Candidate explanation.** The timed truth of brain regions is fitted only on donors with brain collected. A
  subset-specific offset between internal and recorded time is removed by centring only when all tissues share donors.
  - **Check (to register; one run):** truth and clocksync both restricted to donors with brain samples. The split
    vanishes if the subset is the cause, and persists if the cause is a brain-specific deviation within clocksync.
  - Testis (male donors) can be checked the same way.

## 6. Recommended order
1. Register the E4 validation on GTEx window draws (§2). If it passes, run E4 on the compartments whose offsets carry
   claims under hospital hours, then on lesions and cancer cells.
2. Package the bracket (Proposal 2) and the off-plane option of `gene_loadings` in clocksync, with tests.
3. Register the Q4 donor-subset check.
4. Add the identifiability sentence of §1 to Methods.
