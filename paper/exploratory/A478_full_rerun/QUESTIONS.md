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
8. **Real-shape null on GTEx.** Scaling C2's per-replicate cost suggests 1-5 h per two-group GTEx run even at 200
   permutations; measured on E1 tonight.
9. **Old A470 design workarounds kept** (from the A470 scripts, reported as friction, not as compass options):
   C1 / C2 blank a `stratum` column that equals the group label; E3 / 5.3b choose anchors by a script filter
   (stromal classes with >= 5 patients). Should compass offer "anchors = these classes where they have >= n donors"?
