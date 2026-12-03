# Testing the compass readings, not the template (2026-12-03)

**Status.** EXPLORATORY, NOT REGISTERED. The user authorised GTEx tests without registration and simulations on
2026-12-03. GTEx fast deaths only, aggregates only. Scripts and outputs: `exploratory/readout_consistency_2026-12-03/`.
Follows A461 (no shape flag) and A462 (brain gap not a donor-subset effect).

## Bottom line
- **The inconsistency large enough to matter is phase compression.** Untimed offsets are pulled towards the body's time
  relative to clock-time offsets.
  - Over the whole day by about 15 % (kappa 0.85); under 08-18 h by about 25 % (kappa 0.76).
  - These values are after removing the dilution caused by noise in the timed truth.
  - A living, timed dataset agrees: skin dermis minus epidermis reads -1.58 h untimed against -1.98 h timed (ledger
    1.4), a ratio of 0.80.
  - Volumes are recovered over the whole day (relative-amplitude slope 0.99).
- **It explains both open anomalies.** A459's anti-correlation and A462's brain gap are compression applied to the brain
  regions' early position (3.16 h before the other tissues in timed offset) plus noise in the timed truth. They are not
  brain-specific and not a waveform effect.
- **The host is not the cause.** The same compression appears on a free host, on the paper's peripheral host and on a
  brain-only host.
- **Two candidates are ruled out.** Ellipses with independent noise do not compress in simulation, and adjusting for
  ischaemic time or RIN does not remove it.
- **Best candidate mechanism:** a shared non-clock component that enters every compartment's clock plane along one
  direction, without rotating with the compartment's offset.
  - The host absorbs it and pulls each compartment towards the host's phase, quiet compartments most.
  - At the size estimated on GTEx it reproduces both the compression and the brain gap in simulation.
- **Proposed tests:**
  - T1, calibrate the offset scale against time wherever times exist;
  - T2, an untimed rotation test for the common component, which needs one more fix before use;
  - T3, host-composition invariance (cheap; negative in GTEx).

## 1. What A461 changed
A test of the template flags harmless departures: real tissues depart from the 14-gene template off the clock plane
almost everywhere. Under hospital hours no test can see the in-plane shape (the curvature limit). A useful test therefore
has to act on a reading, by checking an invariance the model predicts, and be calibrated where the truth is known.

## 2. The inconsistency: offsets are compressed
GTEx, 40 tissues, global waveform. Each tissue is read on the paper's peripheral host and compared with its own timed
estimand (conformal loading on the time of death).

| check | whole day | 08-18 h | source |
|---|---|---|---|
| naive slope of error on timed offset (free / peripheral / brain host) | -0.170 / -0.183 / -0.116 | -0.444 / -0.442 / -0.403 | `summaries.csv` |
| kappa, split-half instrument (median; 5-95 % over 200 splits) | 0.852 (0.778-0.948) | 0.762 (0.691-0.857), against the whole-day truth | `compression_iv.csv` |
| brain regions minus other tissues (free / peripheral / brain host, h) | +0.42 / +0.44 / +0.33 | +0.37 / +0.34 / +0.20 | `host_blocks_summary.csv` |
| truth noise in that contrast, 90 % range of half-to-half differences (h) | -0.65 to +0.67 | -0.70 to +0.70 | `compression_iv.csv` |
| slope after adjusting each tissue for ischaemic time, RIN or both | -0.165 to -0.209 | -0.405 to -0.451 | `nonclock_adjust_summary.csv` |
| clocksync on synthetic data (A459 ellipses, independent noise, exact truth) | +0.04 +- 0.11 | +0.10 +- 0.13 | `summaries.csv` |
| relative amplitude: slope on timed, median abs log2 error | 0.99, 0.082 | 0.85, 0.285 | `summaries.csv` |

- **Dilution of the naive slope.** Regressing on a noisy truth biases the naive slope downwards; the instrument (two
  independent donor halves) removes that bias. The window truth alone is too noisy (kappa 0.90, range 0.40-1.71); the
  window row is therefore read against the whole-day truth.
- **The brain gap.** In timed offset, brain regions sit 3.16 h before the other tissues (`host_blocks_tissues.csv`), so
  a 15 % compression predicts +0.47 h against the observed +0.44 h. The full-sample truth noise in this contrast is
  about +-0.33 h at 90 %.

## 3. Mechanism: a common non-rotating component (best candidate)
- **The model.** Cross-covariances of clock-plane states between tissue pairs (own noise does not enter them).
  - Model A, clocksync's: C_kl = Z_k S_f Z_l^T.
  - Model B: A plus one common term S_g.
- **GTEx fit** (`common_factor_summary.csv`, `common_factor_boot.csv`).
  - The common term is a line along the 4.9 h / 16.9 h axis (minor/major 0), as A456 found in ventilated donors.
  - Its trace is 0.33 (90 % bootstrap interval 0.24-0.42). Model A's slope is -0.192 (-0.277 to -0.129); model B's is
    -0.011.
- **Simulation** (`sim_common_factor.csv`, exact truth).
  - A line of trace 0.34 makes model A compress (whole day -0.20 +- 0.10, window -0.23 +- 0.12) and gives a brain gap of
    +0.68 / +0.89 h. Without the line: +0.04 / +0.10, gap -0.05 / +0.01.
  - But model B also absorbs about 0.21 of spurious common variance from shapes shared within the brain block, and so
    overcorrects (slope +0.22 with or without the line).
  - The real line is therefore probably about 0.15-0.25, and model B is not yet a correction.
- **Not settled.**
  - Importing the whole-day line into 08-18 h does not remove the window compression (-0.445 to -0.327;
    `common_factor_import.csv`), so hospital hours carry more than this line.
  - The block-term variant (an extra term shared only inside a block of similar compartments, which should stop the
    spurious absorption) was too slow to fit and is untested.

## 4. Proposed tests
**T1. Offset-scale calibration (primary; any timed data).**
- kappa = cov(untimed, timed_B) / cov(timed_A, timed_B), with timed offsets from two independent donor (or animal)
  halves and many random splits.
- It measures in compass units how much phase readings are compressed against clock time, and turns them into
  clock-time statements (divide by kappa, with its interval).
- Done here for GTEx. To run, registered: baboon (all tissues timed), the mouse timed datasets (A111, A129 designs), the
  living skin layers (1.4), and the figure 1 benchmark designs (n 40 and 80, window and whole day), giving kappa as a
  function of host spread.

**T2. Rotation test for a common non-rotating component (untimed flag; any cohort with several compartments).**
- Fit model A and model B (+ block terms) on pair cross-covariances.
- Flag when S_g is beyond its bootstrap null and beyond the spurious level calibrated by simulation at the cohort's
  design.
- Report each compass reading under A and B as a bracket.
- Before use it needs:
  - (i) a fast solver (alternating updates instead of generic least squares);
  - (ii) the block terms, calibrated in simulation (no line: S_g at 0; line: recovered);
  - (iii) validation against kappa on GTEx and baboon.
- clocksync candidate: `Dataset.common_component()`.

**T3. Host-composition invariance (cheap).** Read each compartment on hosts with and without its own block (organ
system, cell family); flag readings that move by more than a set amount beyond donor-bootstrap noise. It catches block
contamination. It is negative in GTEx (brain regions identical on free, peripheral and brain hosts), which is how the
brain gap was ruled out as a host effect.

## 5. What compression does to the compass
Divide phase readings by kappa (0.76-0.85, design-dependent; to be measured per design by T1).

| claim | reading | in clock-time units | consequence |
|---|---|---|---|
| 1.4 / Fig 1E untimed = timed | -1.58 vs -1.98 h | ratio 0.80, the same compression | say "untimed offsets are about 20 % smaller than timed ones", not "equal" |
| 2.3 cell types within about an hour | spread 0.8-1.6 h | about 0.9-2.1 h | "within one to two hours" |
| 4.5 psoriatic delay | core -0.96 h, 14 genes -1.51 h | larger if the paired readout is compressed alike | conservative; check the paired design under T1 or T2 |
| 4.3, 4.6 phase bounds | 0.2-1.1 h; MDE 0.69 h | about 0.25-1.45 h; 0.8-0.9 h | state bounds in clock-time units |
| 4.2 brain death, reordered | D_rho | checked (§7): the common component is smallest in organ donors, and removing it does not restore the order | not affected |
| 2.1, 3.1, 3.3, 4.1 volume and coupling | \|z\|, z2, psi | whole day: volumes recovered (slope 0.99); 08-18 h: about 15 % compressed | small; the common component also adds to shared rhythm in quiet compartments, a point for T2 |

## 6. Next
1. Register T1 on baboon, mouse and the benchmark designs (kappa per design).
2. Build T2 (fast solver, block terms) and calibrate it in simulation before any real-data use.
3. Register the brain-death check (D_rho with the common component removed), a follow-up to A456.
4. Ledger wording for 1.4 and 2.3 once kappa is registered.

## 7. Follow-up (2026-12-03, user: "My original question was about the method"): brain death, and cell-type readings without a timed check

**Brain death is not affected** (`braindeath_common.py`; A317 inputs, 12 body tissues).
- Common share of the pair covariance (median over draws): organ donors 0.136, ventilated post-mortem donors 0.242 (trace
  0.211 vs 0.648). The common component is smallest in organ donors, not largest.
- Arrangement rho against fast deaths, raw / with the common term removed: organ donors 0.057 / 0.052; post-mortem
  0.678 / 0.748. Removing the component does not restore the order.
- A component of the organ-donor size added to the fast-death arrangement, at the organ-donor design, leaves rho at a
  median 0.871 (5-95 %: 0.606-0.937; 0.815 without it).
- The reordered reading does not come from this mechanism.

**What a wrong waveform does to cell-type readings.** Synthetic test (`sim_capture.py`): a target whose 14-gene loadings
are a GTEx tissue profile, or the global waveform with random amplitude (log SD 0.3, 0.6) or acrophase (SD 1, 2 h)
noise. Its template-free volume is held fixed. The comparison is with the correct-shape target, at n 40 and 80, at target
coupling 0.6 and 0.3.

| reading | whole day | 08-18 h |
|---|---|---|
| coupling (difference) | -0.086 to +0.037 | -0.088 to +0.047 |
| own noise psi (ratio) | 0.96-1.46 (the ellipse goes into psi) | 0.97-1.16 |
| volume z2 (ratio) | 0.73-1.24 | 0.73-1.38 |

- **Coupling is preserved.**
- **Volume moves either way.** The template's genes fall in two antiphase clusters (about 9 h and 21 h), so a shape
  with more amplitude on the well-represented genes reads louder. "The template only deflates" is wrong.
- **The capture share measures the departure, not its effect.** The share q = 1 - off-plane fraction^2 is recovered
  untimed: median absolute error 0.005-0.006 in simulation; on GTEx, untimed against timed r 0.83 under 08-18 h (median
  absolute difference 0.04); peripheral tissues median 0.97, brain regions down to 0.67 (`gtex_capture.csv`). But q
  does not predict the sign of the volume error.

**Method improvement: the template-free volume** (`Dataset.template_free`, clocksync d4c574d).
- **What it reads.** The noise-corrected clock-gene variance explained by the host, over all 14 genes. It uses no
  template amplitude or acrophase.
- **Simulation** (`sim_free_volume.py`, ratio to the correct shape):

| design and shapes | template-free volume | z2 |
|---|---|---|
| whole day, amplitude / acrophase / tissue profiles | 0.999-1.012 / 0.972-0.992 / 0.978-1.002 | 0.797-0.943 / 0.845-0.895 / 0.818-1.141 |
| 08-18 h, amplitude changes | 0.955-1.050 | 0.847-1.005 |
| 08-18 h, tissue profiles | 0.731-1.126 | 0.741-1.396 |
| 08-18 h, acrophase changes | 0.827-0.943 | 0.823-0.961 |

- **Precision.** Median robust CV 0.10-0.11 against 0.14-0.23 over the whole day; 0.19-0.25 against 0.21-0.30 under
  08-18 h.
- **GTEx whole day, against a timed volume from all 14 genes:** r 0.980 against 0.967 for z2; median absolute log2
  difference 0.244 against 0.304 (`gtex_free_volume.py`).
- **What it fixes.** Over a whole day it removes the template from the volume reading. Under hospital hours it removes
  the relative-amplitude part, which was the open question for cell types, and halves the extremes.
- **What remains.** Acrophase changes still move any volume read under hospital hours: a gene peaking at the edge of
  the sampled hours is not seen. That is a design limit.
- **Offsets.** Under hospital hours they stay template-dependent (bracket). Cell types sharing a shape cancel in their
  relative offsets.

**Consequences for the compass (proposed).**
- Volume or own-noise differences of 2-fold or more cannot come from the template:
  - lymphocytes;
  - cancer cells' z2 near 0;
  - psi 1.7-6.9 times the fibroblasts' (T32).
- A difference of about 30 % between compartments of different classes is within the template's range, so read it with
  `template_free` before it is a claim. Between compartments of one class (tumour against normal fibroblasts, 0.685) the
  shape is shared and the relative volume is not moved.
- Coupling claims are unaffected.
