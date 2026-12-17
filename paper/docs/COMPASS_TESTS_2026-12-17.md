# Every test compass runs, and what each can cost (2026-12-17, after A507)

Source: `clocksync/src/clocksync/compass.py` (flags listed from `_flag` calls; roles read from the code).

## The point that settles the false-negative question

Only tests that **withhold a call** can raise the false-negative rate. A test that only **flags** a call leaves
every verdict as it is: it changes how the call is worded, not whether it is made. Compass has many flags, but only
a few conditions that withhold a call:

| call | conditions, all required (AND) | which can cost power |
|---|---|---|
| anything after stage 2 | gate: shared clock-plane covariance beats shuffled donor pairing (p_pairing < 0.05) **and** its clock share beats permuted acrophases (p_acrophase < 0.05), on the anchors only | yes (a failed gate stops the run) |
| group difference on an axis (less/more coupled, quieter/louder, noisier/steadier, shifted) | 1. permutation p after multiplicity (Holm over declared, BH over the rest); 2. beats the companion compartments on the same permutations (only if `controls` are given); 3. \|z\| above the 95th percentile of every gene-set family (off-plane planes, matched, responsive) | 1 and 3 always; 2 when chosen |
| "steady" | every axis non-significant **and** equivalent within the margins (TOST) | yes, by design (a strict claim) |
| "detached" | 1. stage-1 pattern C significant (BH); 2. C beats the gene sets; 3. coupling upper bound < 0.30; 4. **not shape-limited (A507, new)** | 4 only removes detached calls of compartments that do track the host |
| person volume, arrangement (reordered), body-wide statistics | permutation p **and** beats the gene sets (body-wide: Holm over the statistics) | yes |

Everything else in this document is a flag or a descriptive column. A507 adds one withholding condition (detached
item 4) and one flag ("shape changed"). Item 4 can only lower the number of detached calls. In simulation it kept
0.995-1.000 of real detachments and 1.000 of partial couplings (A507 H507.2), so its false-negative cost there was
at most 0.005.

## Inventory by stage

Roles: **W** withholds a call or stops the run; **S** changes the data or the host the call is made on; **F** flag
only; **D** descriptive (a number with no verdict attached).

### Input and anchors
| test | role | question |
|---|---|---|
| clock genes present (>= 10), counts or arrays, waveform species, covariates per sample, strata | F | is the input what the method assumes? |
| anchors: learned rule, names recognised, CNS families, two anchors only, free host | F | is the host built from the right compartments? |
| anchor has a stage-1 pattern; anchor shares a rotation with another anchor | S (dropped if >= 3 remain), else F | is each anchor clock-shaped and connected? |

### Stage 1: pattern, per compartment, no host
| test | role | question | overlap |
|---|---|---|---|
| signed coherence C vs acrophase-shuffle null (BH) | F ("no pattern"); W only inside "detached" | do the clock genes covary in the clock's phase relations? | gate acrophase test (stage 2) on the anchors |
| C vs gene-set families | F; W only inside "detached" | is that pattern specific to clock genes? | the gene-set checks of stages 2, 3 and 4 |
| iota (the anchors' state: a 2-D clock or a line) | D (hospital hours: mostly "undecided", A504a) | does the shared state turn? | none |
| smallest detectable clock when no pattern | D | what a negative excludes | none |

### Stage 2: shared time, anchors only
| test | role | question | overlap |
|---|---|---|---|
| gate: pairing p and acrophase p | **W** | do the anchors share one clock-shaped state? | stage 1 C on each anchor |
| leverage: gate without each donor (A504a) | F | is the pass carried by one donor? | none |
| gate pairing z vs gene sets | F | could a non-clock programme pass the gate? | stage 3 shared time, stage 4 gene sets |
| gate bound when it fails | D | smallest shared clock the gate detects | none |

### Stage 3: reading, per compartment
| test | role | question | overlap |
|---|---|---|---|
| shared time vs pairing null and vs gene sets (model-free) | F ("shared time not shown", "coupling not clock-specific") | is c a coupling to the host's clock or just a size? | gate gene sets (stage 2), pattern gene sets (stage 1) |
| contamination: ambient upper bound vs share needed | F | could shared time come from other compartments' counts? | none |
| boundary, loading below noise, collapsed host | F | is the estimate at a limit or a failed fit? | none |
| no stage-1 pattern | F | is the reading weak? | stage 1 |
| **shape-limited (A507; replaces "low capture")** | F; W inside "detached" | does it track the host off the waveform plane, so that coupling may be under-read? | template-free volume ratio (stage 4) |
| detached | call (conditions above) | a clock of its own, not keeping the host's time | |

### Stage 4: comparison of two groups
| test | role | question | overlap |
|---|---|---|---|
| matching on covariates, strata with one group, imbalance left | S / F | are the arms comparable on what changes rhythm strength? | none |
| coverage of the day (host anisotropy), matched if different | S / F | do the arms sample the same span of the day? | phase spread |
| arms differ > 1.5-fold in host spread ("phase spread", "noise and spread") | F | can spread alone move z2, psi or the joint distance? | coverage |
| arms differ in gene noise or depth | F | can noise alone move psi, d* or amplitude? | gene-set check |
| anchor moved between arms | F (re-read off since A464) | is the reference itself changing? | none |
| per-axis call: significance, companions, gene sets | **W** | the call | stage 2 and 3 gene-set checks |
| equivalence (TOST) | W for "steady" | what is excluded | none |
| shape bracket: re-read with 31 plausible shapes | F ("shape-fragile") | is the call kept under every plausible shape? | shape null, template-free ratio |
| real-shape null: simulated with real shapes and no difference (paper mode, uncalibrated) | F ("shape null") | can a template mismatch produce this call at this design? | shape bracket |
| template-free amplitude ratio disagrees in sign | F ("volume template-dependent") | is a volume call the template's? | shape bracket (volume) |
| offset shift within the anisotropy-driven shape bias | F ("shift within shape bias") | is a shift the template's? | shape bracket (offset) |
| **capture lower in the less coupled arm (A507, new)** | F ("shape changed") | is a coupling difference a shape difference? | shape bracket (coupling); A507: off-plane shape changes that the 31 plausible shapes do not span |
| core loop: paired 14-gene minus core-loop difference | D (attribution only, never withdraws a call) | do PER1, PER2, NR1D1 carry the effect? | none |
| body-wide statistics, Holm over them | W for their own calls | a body-wide change | per-compartment calls |
| arrangement (reordered) / D_rho vs baseline | W for "reordered" / D | did the order of compartments change? | none |

### Stages 5 and 6, and options
| test | role |
|---|---|
| person volume vs gene sets | W for its own call |
| per-donor phases: window-dependent | F |
| known times: untimed reading vs the clock | D |
| exposure trends (stratified, uncalibrated) and pairs | W for their own calls; F for covariates and gene sets |

## Where the tests overlap

1. **Non-clock programmes (gene sets) are tested in four places.** Stage 1 (pattern), stage 2 (gate), stage 3
   (shared time) and stage 4 (each call). Only stage 4 withholds a group call, and only stage 1 withholds
   "detached". Stages 2 and 3 are flags that ask almost the same question: the gate's pairing z on the anchors and the
   shared time of each compartment. This is the double testing raised for the glucocorticoid axis: it does not cost
   power, but four answers to one question make the output harder to read.
2. **Template shape is checked by seven readouts.** Shape-limited, bracket, real-shape null, template-dependent
   volume, shift within shape bias, noise and spread, shape changed. All are flags. They split into two kinds:
   - in-plane, plausible shapes: the bracket (re-read on the data) and the shape null (simulated). Same question,
     two estimates; the shape null is the costly one and is uncalibrated;
   - off-plane, implausible shapes: shape-limited and shape changed (A507), both template-free; and the sign check of
     volume calls, also template-free.

   The other two (shift within shape bias, noise and spread) are design channels (unequal anisotropy or spread) through
   which any shape error reaches offsets or psi.
3. **"Is the host a clock?"** Gate acrophase test, stage-1 C on the anchors, iota, gate gene sets, leverage. Only the
   gate withholds; the rest are flags or descriptive.

## Possible simplifications (not made; for discussion)

- Report the gene-set checks once per question: stage 2 for the host, stage 4 for each call, the detached rule for
  detachment. Stage-3 shared time would then become a descriptive column, not a flag.
- Merge the shape readouts into one per-call column: "shape: robust / fragile (in-plane) / changed or limited
  (off-plane)". Keep the shape null only if its calibration is done; otherwise drop it from fast mode.
- Print a short block in the summary that separates "conditions of this call" from "warnings about this call".
