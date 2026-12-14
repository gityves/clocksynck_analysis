# Two readouts, person loudness, detection limits and the brain-death order (2026-11-20)

You are the lead agent of the sccc paper. This task follows A335 and section 9 of the independent review
(`docs/reviews/plan_review_2026-11-19.md`). A335 showed that splitting the clock genes is informative:
- person loudness sits on PER1, PER2 and NR1D1 (A331 falls on the core loop);
- ICU loudness sits on the core (A315);
- under night shift the core loop moves further than the 14-gene clock (A257).

Four aims:
1. make that split the paper's measurement;
2. settle the person factor of claim 1;
3. put a detection limit beside every "kept";
4. test the brain-death order on the core loop.

## Read first
1. `CLAUDE.md`; review section 9.
2. These entries in `registered_experiments.md` and `results_preliminary.md`:
   - A335: core-loop definition and companion rule;
   - A329: the departure on the core loop;
   - A331 (`exploratory/P1_person_loudness/scripts/score_a331.py`): its power stage measured the GTEx person spread on
     A312 rows;
   - A312;
   - A317 and A318 (`exploratory/A317_braindeath_confirm/scripts/score_a317.py`, `score_a318.py`);
   - A136.
3. `PAPER_PLAN_2026-11-19.md`: section 5 (main-figure panels) and section 6.2b.

## Facts to use (derived by the reviewer; verify before relying on them)
- **Amplitudes in the shipped `cs.gtex()` waveform.** PER1 has the lowest amplitude (0.054, sd 0.444). PER2 is 0.222
  (peak 11.7 h) and NR1D1 0.323 (peak 3.6 h): amplitude ranks 14, 6 and 3. A335's limits line ("the core loop loses the
  three highest-amplitude genes") is wrong. The correction is noted in the A335 results entry (2026-11-20); the
  registration stays as committed.
- **What dropping the trio costs.** The trio holds 16 % of sum (amp / sd)^2, but it fills the clock plane's weaker
  direction. The second singular value of the sd-scaled design is 0.98 with 14 genes and 0.64 on the core loop. A
  core-loop fall in a magnitude statistic (leverage, Q, C, rho) can therefore be lost precision rather than leakage.
  The gene-drop null in part 1 is the control for this.
- **Night shift is already seen.** The core shift minus the 14-gene shift is positive in 10 of 11 subjects (median
  1.91 h; `A335_review_batch/output/a335_1a_per_subject.csv`). "The trio moved less" is therefore not blind for its
  point estimate or its sign count.

## Part 1. Two readouts for every main-figure statistic

**Scope.**
- Every human statistic in the main panels of Figures 1, 2, 4, 5 and 6 (PAPER_PLAN section 5).
- Figure 3 only where a core-loop value exists (A264, A266, A269).
- Mouse panels: run with Per1, Per2 and Nr1d1 dropped where the script takes a gene list; otherwise list them as not
  run, with the reason.

**Order.** Figure 1b (A252, A256) first: surgical stress induces PER1 and PER2 over the same hours, so the rotation with
elapsed hours must hold on the core loop. Then Figures 4, 5 and 6, which carry the frame; then Figures 1c, 1d and 2.

**Inventory**, committed with the registration. For each statistic:
- entry, script and output;
- registered criterion;
- existing core-loop value (A335, A329, A321, A264-A269, A136);
- runtime.

**Readouts per statistic.**
1. **14 genes.** Reproduced exactly before any new value is read.
2. **Core loop (11 genes).** Companions restricted to the core positions (the A329 / A335 rule).
3. **Trio contribution.** The paired difference 14 genes minus core loop, on the same bootstrap or permutation draws,
   with its 90 % interval.
4. **Gene-drop null (new).**
   - Recompute the clock statistic on every 11-gene subset: all 364 drops of three genes from 14. Companions are not
     needed here.
   - Report the trio drop's percentile among all drops. Use the statistic's magnitude, in the direction of the original
     effect.
   - Also report its percentile among the drops whose sd-scaled design has both singular values within +-20 % of the
     trio drop's (1.88 and 0.64). Give their number; if fewer than 20, read only the all-drops percentile.
5. **Trio alone.** PER1, PER2 and NR1D1 with GTEx amplitudes and phases, companions restricted to the trio positions.
   Descriptive, and reported only where its gate is computable and passes.

**Readings (fixed now).**
- Each statistic keeps its own registered criterion on the core loop: holds, falls or at the line.
- A fall reads "carried by PER1, PER2 and NR1D1" only if the trio drop also lies below the 10th percentile of the
  gene-drop null. Otherwise it reads "not decidable: precision".
- No statistic is dropped after scoring.

**Night shift (Figure 1d).**
- First fix the swap-test tie: `p_ctl_minus_mis` is 0.0 in A335, which an exact swap test cannot give. Compare with a
  tolerance.
- The one new layer statistic (blind) is the per-subject trio-alone shift, with its gate.
- Report the 14-genes-versus-core difference as not blind.

## Part 2. Person loudness in GTEx on the core loop

**Statistic.**
- A331's leverage: the residualised radius correlation of `clocksync.elasticity.radius_covariance`.
- Computed between two half-host states of the same donor, from the 20 random tissue halvings of A331's power stage
  (fast deaths, A312 rows, 27 peripheral tissues).
- Take the median over halvings.

**Companions.**
- 200 expression-matched and 200 responsive sets on the same halvings. The matched sets are decisive, because they
  absorb a technical scale shared by a donor's tissues.
- A persons-permuted null gives p.
- Three versions:
  - 14 genes: not blind for the clock value, which A331's power stage used;
  - core loop: blind;
  - the gene-drop null of part 1.

**Covariates.** Fast deaths only, so death type is fixed. Age, ischaemic time and RIN tertiles as descriptive strata,
aggregates only.

**Readings (fixed now).**
- **Holds on the core loop** (above the matched q95, p < 0.05):
  - person loudness is a clock property in deaths, not shown in living tissue (A331);
  - Figure 4f keeps GTEx, labelled post-mortem.
- **Falls, and the trio drop is below the gene-drop 10th percentile:**
  - restate claim 1: "organ and cell class set the clock's loudness; between persons, loudness varies through PER1, PER2
    and NR1D1 (cause open, A329)";
  - Figure 4f becomes a two-readout panel;
  - "person" leaves the factorisation.
- **Falls within the gene-drop range:** "not decidable: precision". The person factor stays open and leaves the
  headline.

## Part 3. A detection limit beside every "kept"

**One row per claim of no change in the main figures:**
- time kept in ICU, chronic disease, tumours and lesions;
- class time;
- composition;
- brain-death loudness;
- the departure not growing.

**Each row gives:**
- the statistic, and the observed value with its interval;
- the registered MDE in native units;
- the MDE in hours (time) or fold amplitude (loudness);
- the nearest positive control on the same statistic:
  - A322 (mouse daytime feeding, by organ);
  - A201 (aorta jet lag, -2.86 h);
  - A319 (mouse central clock lost);
  - A257 (night shift, 4.06 h on the core loop);
  - A317 (brain death).

**Missing MDEs.** Where no MDE exists in hours or fold, compute it with the existing power machinery:
- one organ shifted by x h, or organ phases dispersed with SD x h;
- amplitude scaled by f;
- 80 % power at the registered alpha.

This is a power-only stage: no observed value is used. No verdicts.

**Output.**
- `detectability.csv`.
- A Figure 5a proposal: draw each condition's detection limit as a circle around the origin of the two-axis map. An
  arrow inside its circle then reads "not detectable", not "no change".

## Part 4. The brain-death order on the core loop

**Test.** A317 H317.1 as registered:
- D_rho = rho(post-mortem, fast) - rho(organ donors, fast);
- organ donors drawn to 79, 20 times (seed 317);
- 2,000 relabellings;
- matched and responsive q95.

Run it on the core loop with companions restricted to the core positions. Add the gene-drop null of part 1 and A318's
ischaemic-time and RIN adjustment. Every core value is blind; A136 dropped only PER1 and PER2 (0.458).

**Readings (fixed now).**
- **Holds** (A317's three conditions on the core loop):
  - the rearrangement is in the core clock, which answers the leakage objection;
  - donor-management glucocorticoids acting on the core are still not excluded (A136's gate failed); say so.
- **Falls, and the trio drop is below the gene-drop 10th percentile:**
  - the rearrangement is carried by the signal-inducible genes, as high-dose methylprednisolone in donor management
    would produce;
  - "central drive lost" becomes one of two readings, and Figure 5b says so.
- **Falls within the gene-drop range:** not decidable on the core loop. Figure 5b keeps the 14-gene result with that
  caveat.

## Rules
- **Registration.**
  - One amendment (the next free ID; A336 at the time of writing) with four parts.
  - Registered and committed before any new value is computed.
  - State per part what is not blind (see "Facts to use").
  - A power stage first where a part has none; one scoring run per part; no rule relaxed after scoring.
- **CLAUDE.md applies:**
  - companions on the same draws;
  - the covariate rule;
  - never write GTEx per-donor rows, times of death or protected phenotypes; aggregates only;
  - numbers in text come from output tables;
  - jobs over 20 min go through `paper/common/run.sh`;
  - at most 16 workers.
- **Subagents.** Subagents (Sonnet 5.5) may run inventory items, at most two at a time. Verify every number they return
  against the CSVs.
- **Not in this task:**
  - the wording fixes of review section 9 (applied on 2026-11-20 in PAPER_PLAN, the A335 entry and VERDICT_TABLE);
  - the outward-facing steps (STARNET, the in-house jet-lag data, TwinsUK visit times);
  - downloads.

## Deliverables
- **Docs.**
  - The registration, and a results entry in A335's format with its `src` comment.
  - VERDICT_TABLE rows and a PAPER_PLAN 6.2b row.
  - The registered readings applied to PAPER_PLAN sections 4 and 5: claims 1 and 3; Figures 1b, 1d, 4f, 5a and 5b.
- **Outputs**, in `paper/exploratory/<ID>_two_readouts/output/`:
  - `inventory.csv`;
  - `two_readouts.csv`, per statistic: 14 genes, core loop, trio contribution, gene-drop percentile, reading;
  - `person_gtex.csv`;
  - `detectability.csv`;
  - `braindeath_core.csv`.
- **A report to the user:**
  - the two-readout table in brief;
  - the decision on the person factor;
  - the brain-death reading;
  - every claim whose wording changes.
