# A478: friction points and design questions for the user

Collected while running A478 autonomously (2026-12-10 night, 28 workers / 120 GB until 09:00). Each item: what was
seen, where, what was done (if anything), what needs a decision. Decided items are marked **decided**.

## Decided (2026-12-10 evening)

1. **decided** Gene-set gate permutations: stage 2 ran the full gate (1000 permutations) on each of 200 gene sets in
   paper mode (C3: 87 min). Now `gene_set_perm` (paper 100, fast 30), like every other per-set statistic.
2. **decided** Real-shape null permutations: 30 simulated data sets x 500 permutations (C2: 38 of 43 min). Now
   `shape_null_perm` = 200; the shape bracket and core-loop p-values keep 500.

## Fixed (bugs, each with a test; no default changed)

3. Paper-mode real-shape null crashed when a clock gene was dropped from the input (C1: CLOCK absent). Fast mode never
   ran the stage, so A470 / A475 could not see it. Profiles now follow the run's genes.
4. A bulk file given to compass with `samples=` was read whole (`pd.read_parquet`, 23 GB for the fetal table); only
   `from_bulk` / `read_pseudobulk` had the chunked reader. Now one shared `io.read_bulk_file`.
5. Template-free amplitude ratio can be -inf / +inf (zero template-free volume in one arm; A475 E1 brain cortex); the
   "volume template-dependent" check skipped it silently. Now read as a direction.
6. Warnings: `ambient_upper` divide by zero (cannot change a value; silenced with a comment); pandas fragmentation
   warning from `read_wide` (removed).

## Open questions

7. **fixed (performance only)** Arrangement stage cost (E1: 52 min): each permutation rebuilt every compartment
   pair's donor index in pandas and centred with an n x n matrix. Now indexed once per table, masked per permutation,
   stratum means subtracted: ~9x faster (121 -> 13 ms per call at E1 size), identical within 1e-9 (clocksync
   cb9af0d). Also speeds D_rho (E6) and the reliability bounds.
8. **Real-shape null on GTEx: resolved, it was the core-loop bootstrap (item 12).** The section logged as "real-shape
   null" took 151 s (age) and 263 s (smoking) in runs without a call, but 1970 s (copd, one call) and 3017 s (E1)
   in runs with calls: the time was the serial core-loop paired bootstrap that followed without a progress line. The
   shape null itself costs ~2-9 s per replicate (C2: 30 replicates in 143 s serial), and permutations are a small
   part of it (C2 one replicate: 11 s at 20 permutations, 14 s at 200).
9. **Old A470 design workarounds kept** (from the A470 scripts, reported as friction, not as compass options):
   C1 / C2 blank a `stratum` column that equals the group label; E3 / 5.3b choose anchors by a script filter
   (stromal classes with >= 5 patients). Should compass offer "anchors = these classes where they have >= n donors"?
10. **Friction (stage-5 outputs).** With the moments control, `shared.csv` prints `person_leverage` (fitted, 0.785 in
    the organ run) next to `person_responsive_q95` (0.628), but the threshold belongs to `person_moment_leverage` (0.713;
    off-plane q95 0.498); `person_matched_q95` is empty. A user comparing the printed leverage with the printed q95
    compares two scales. Proposal: print the gene-set comparison as one line (moment leverage vs families) and drop
    the empty matched column. Cosmetic / clarity; no value changes.
11. **fixed (performance only)** Detection-bound cost in paper mode: stage-1 bounds (100 simulations x 200
    permutations per not-detected compartment, up to 7 sizes) ran one compartment after another on one core (~100 s
    each, ~45 min on a 28-type atlas) while the run's other workers idled. Now compartments run in parallel over
    `n_jobs`, each bound unchanged (same seeds; test: identical values for n_jobs 1 and 2). Further cut possible
    (stop a size's replicates once 80 % detection is reached or excluded: same bound, but the printed per-size
    rates would come from fewer replicates): your call.
12. **fixed (performance only)** Core-loop paired bootstrap (`_gene_drop`): 500 bootstrap pairs of contrasts (paper
    `drop_boot`) ran serially on the main process whenever any call existed, although they are read only for a call
    the core loop does not keep; it printed no stage line, so its time showed under "real-shape null" (C2 lane: 2354 s
    logged there; the shape null itself is ~190 s serial). Now drawn only when needed, in parallel over `n_jobs`
    (same seeds, identical notes; test), with its own progress line. E1 (a positive control) was in this loop for
    > 1 h on one core.
13. **Machine note.** 16 physical cores / 32 threads: 28 workers plus the 7 lane main processes (each 50-100 % CPU
    in serial parts) saturate the hyperthreads, so per-process speed drops ~2x against an idle machine; the timings
    tonight are not the single-run timings a user would see.
14. **fixed (bug)** `paired.projector` on a set that repeats genes: responsive sets repeat genes when the tissue has
    fewer responsive genes than clock genes (by design), and `moments._states` passes the table already subset to
    the set; the projector selected the genes a second time, so each repeat multiplied (14 genes -> 40 columns) and
    stage 5 crashed. p23 lung failed after 80 min (the moments person-volume control needs the responsive family).
    The old code crashed on every such set, so no reported value changes; test, rerun of p23.
    *Design question:* repeating genes inside a responsive set (pool < 14 genes) makes the family less independent;
    a single-cell lung table has few responsive genes. Should compass flag a responsive family whose sets repeat
    genes (it no longer warns, A475), or use `responsive_broad` there?
15. **Fast-mode gene-set percentiles are unstable.** PAAD malignant (E3): C 0.381, gene-set q95 0.17 / 0.31
    (matched / responsive) from fast mode's 20 sets, 0.32 / 0.49 from paper mode's 200; the "above gene sets" word
    flips. A 95th percentile from 20 draws rests on the top one or two. Should fast mode report "above gene sets"
    only as provisional (or with the rank, e.g. "beats 19 of 20"), or raise its set count for the pattern stage?
16. **fixed (bug)** `Compass.summary()` on a paired run named a column the paired route does not write (`r_core`, the
    core loop's log variance ratio is `log_var_ratio_core`): lesions GSE16134 and GSE57218 crashed while writing
    summary.txt (tables already saved); rerun in ~2 min each. Test.
17. **Memory at load (GSE151243).** The lesion series was killed at the 12 GB cap 12 s after start with 4 workers and
    ran in 2 min with 1 worker: the workers each hold a copy of the array matrix. A typical user on a laptop would
    hit this; should compass pass large inputs to workers by memory map (joblib does it above 1 MB for arrays, not
    for DataFrames)?
18. **E1 caliper companion (registered rerun, ischaemic-time SMD 0.38 after default matching).** With caliper 0.2
    (45 donors per arm instead of 79; all SMD <= 0.04) the body shared rhythm keeps its size: -0.609
    [-1.086, -0.133], p 0.012 (default -0.634 [-0.981, -0.287], p 0.001, "quieter"), but the verdict is "moves with
    gene sets: not called" (detectable effect 1.40 vs 1.00 by default). Positive control passes on the default
    run as registered; the matched companion is same-direction, same-size, underpowered against the gene sets.
    How should the paper state E1: default with the companion beside it (CLAUDE.md covariate rule)?
19. **Body table under moments shows thresholds that did not decide the call.** E1 default: |z| 3.58, printed
    responsive_z95 4.78 and off_plane_z95 3.46, verdict "quieter". Under `gene_set_stat="moments"` the body state
    comes from the moments control (its own statistic), while the z95 columns are those of the z-scale families. A
    reader sees a call below a printed threshold. Should body.csv carry the moments statistic and its thresholds
    (as stage 5 does: moment_leverage vs off_plane_q95 / responsive_q95) instead of, or beside, the z95?
20. **E5 htn: the one module call does not survive age balance.** Default matching leaves age at SMD 0.80 (RIN 0.29);
    the default run calls Artery - Aorta "louder" (as A475: 1 module call). The registered caliper 0.2 companion
    (age SMD 0.01, RIN 0.05) reads Aorta "undecided" (and Tibial steady -> undecided). E5 obese: no call in either
    run. By the covariate rule, htn is reported pooled vs matched; the Aorta call should not be read as a
    hypertension effect. compass already flags it (flags.csv: "matching left imbalance ... match within a caliper"),
    but the comparison table and summary still print "louder" with no mark. Should a call made on a design left
    unbalanced carry that in its tier or word (e.g. "louder (unbalanced: age)"), as the flag otherwise sits in a
    separate file a user may not read?
21. **E6 organ order vs baseline: 56 min without a progress line** (stage 4, 1683 s -> 5042 s; E6 total 91 min).
    The clock's 200 permutations run serially on one random stream, each with split-half reliabilities
    (REL_HALVINGS_NULL) and RHO_DRAWS subsamples; the 400 gene sets then run in parallel. A seed per permutation
    would let the clock part run over `n_jobs` but changes the draws (not a performance-only change under A478), so
    it is your call. A progress line between the clock and the gene sets is added (cosmetic). The raw D_rho the
    report compares (A475 decomposition 0.555) is another quantity than compass's `estimate_raw` (0.755); the
    registered corrected D_rho is identical (0.810).

## Answers (user, 2026-12-11)

- 9. **decided, then withdrawn** Anchor filter by power: an anchor class used only when stage 1 would detect a
  typical anchor clock (median GTEx peripheral clock, 1.49 global units) at its own donor count and depth, injected
  into its scrambled data. Probed on the A478 single-cell and tumour designs before switching it on: 118 of 151
  anchors flagged, 97 of them with a detected clock in the real data (all 14 HLCA lung anchors, 37-135 donors; IBD
  ileum stroma, 53; BRCA tumour fibroblasts, 103); all 21 anchors without a detected pattern were flagged too, and
  those are already dropped by the A472 rule. The bulk reference size does not transfer to cell-type pseudobulks.
  **User decision:** keep the A472 rule (anchors without a detected pattern dropped when >= 3 remain) only; the check
  is removed (clocksync 76f7634).
- 10. **fixed** Stage 5 prints one scale (moment leverage vs the families); empty `person_matched_q95` dropped
  (clocksync 5f3ad35).
- 11. **done** Detection bounds stop a size's replicates once 80 % is reached or out of reach (same bound, same
  seeds; rates carry their replicate count `n`) (clocksync 814208d).
- 14. **done** A responsive pool smaller than the clock panel switches to `responsive_broad`, flagged "responsive pool
  small" (clocksync 814208d). Of the 48 A478 designs with genome-wide counts, 5 switch: the p23 cell-type atlases
  (lung, colon, heart, liver, kidney; 5 responsive genes expressed, 131-134 broad); the others have 27-28 of 29.
  p23 rerun on the broad pool (run ok, 6612 s): pairing z, matched q95 and anchors unchanged; the responsive q95
  moves both ways. Kidney's pattern becomes clock-specific (z 22.5, matched 18.1, responsive 32.4 -> 16.5); 9
  compartment calls move from "not beyond gene sets" to "beyond" (heart 4, kidney 3, colon 1, liver 1), none the
  other way; lung unchanged; kidney person volume becomes called (0.551 vs off-plane 0.463 / responsive 0.481).
  Old outputs kept in `output_responsive29/`.
- 15. **done** Fewer than 100 sets per family (fast mode): the summary prints the pattern's and the gate's rank
  ("beats 19 of 20") and marks gene-set words provisional (clocksync 814208d).
- 17. **answered** Not the workers: `limit_threads(1)` set OMP_NUM_THREADS=1 before pyarrow loaded, and a one-thread
  pyarrow pool read the 40 x 56k parquet with 13.1 GB instead of 0.82 GB. `limit_threads` keeps pyarrow >= 4 threads
  (clocksync 5f3ad35).
- 18. **decided** E1 is stated as the default run, whose word now carries "(unbalanced: ischaemic time)", with the
  caliper companion beside it (same direction and size, underpowered against the gene sets).
- 19. **fixed** body.csv under moments carries `moment_z`, `moment_off_q95`, `moment_responsive_q95` and the rule
  (clocksync 5f3ad35).
- 20. **fixed** Calls on a contrast left unbalanced by matching end in "(unbalanced: <covariate>)", per compartment and
  body-wide (clocksync 5f3ad35, 3edc61e).
- 21. **done** One seed per permutation for the organ order, chunked over n_jobs (clocksync 814208d). E6 rerun:
  corrected D_rho 0.810 and raw 0.755 identical; permutation p 0.0647 (was 0.0597), z 1.58 (1.65); gene-set q95
  2.41 / 3.33 (2.23 / 3.27; their permutations follow the new seeds too); still "descriptive". Old outputs in
  `output/e6_brain_death_serial_stream/`. **Correction to this item:** the 56 min were not the clock's
  permutations. With a progress line between the two, the clock part takes 21 s and the 400 gene sets 54 min
  (already parallel); E6 total 91.5 min, as before.
