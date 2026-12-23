# Data map, Figure 2 (written 2026-12-23, loaders run; all in `figdata.py` unless stated; run `python figdata.py` for every printout)

Python: `$(conda info --base)/envs/sccc/bin/python`, run from `paper/manuscript/figures/`; `import figdata as D` (also `gtex_binned`, `rings`).
Conventions: clocksync offsets are > 0 = advanced (peaks earlier): **draw the NEGATED offset** (later = clockwise). No per-donor GTEx row is
returned, printed or saved by any loader here.

## a. 40-tissue compass map (hero)
- `D.organ_map()` -> index tissue (40), columns `untimed_off_h`, `untimed_gain` (relative amplitude, whole-day clocksync, 244 fast deaths),
  `coupling`, `n`, `timed_off_h`, `timed_gain` (recorded-time truth i, `A123_working_hours/output/truth_i.csv` column `amplitude`), `system`
  (presentation/scripts/_systems.py), `F_est_h`/`F_truth_h` (A123b design F, `a123b/posthoc_reflect_maps.csv`, the pair the quoted r is computed on).
- Printed: 40 tissues; circular r untimed vs timed 0.967 (design F pair 0.966, as the storyline); systems {adipose/skin/breast 5, brain 13,
  cardiovascular 5, digestive 7, endocrine 3, other 7}; untimed gain 0.25 (whole blood) to 2.23.
- Sources: `presentation/output/organs/couplings_fast.csv` (offset_h, rel_amplitude, coupling, intervals `offset_lo/hi`, `log_amp_lo/hi`).
- Timed truth: Whole Blood has truth i but no truth ii. Blood and testis are the quietest (0.25, 0.38).
- The 40-tissue map includes 13 brain regions (anchor groups differ: brain regions are read against the peripheral host, so their
  amplitude is lower by construction of "brain" coupling; fine for a map, say so).

## b. Hero companion: clock genes against recorded hour of death, loud vs quiet organs (real data, binned)
- `gtex_binned.py` (new): `G.binned(tissues, hardy=(1,2), bin_h=3, min_n=5)` -> (genes, plane) aggregates; `G.rhythm()` -> per tissue `amp_ref`, `peak_h`.
  Written: `data/gtex_binned_genes.csv` (tissue, gene, bin_h centre, n, `log2` = mean centred log2 expression fraction, `sem`; 4508 rows) and
  `data/gtex_binned_plane.csv` (tissue, bin_h, n, x, y; mean clock-plane coordinates in units of the GTEx waveform). 45 tissues, 8 three-hour bins,
  every bin n >= 5 (min 5, the loudest tissues have 5-19 per bin; Skin sun-exposed 16-33).
- Recorded-hour rhythm amplitude `amp_ref` (1 = the GTEx reference waveform), tissues with >= 20 donors, loud to quiet:
  Pancreas 2.41 (28 donors), Esophagus GEJ 2.29, Heart LV 1.82, Aorta 1.77 | quiet: skin sun-exposed 0.73, brain cortex 0.59, Testis 0.40,
  Brain spinal cord 0.43, Whole Blood 0.19 (brain regions 0.4-0.7). Suggested loud / mid / quiet picks, all >= 100 donors: heart LV, skin sun-exposed,
  brain cortex, whole blood (GEJ has only 83 donors and 5-14 per bin).
- Example, heart LV, 3-h bins, log2 relative: ARNTL +1.33 (01:30), -1.40 (10:30), +1.20 (22:30); PER2 -1.32 .. +0.82; i.e. peak-to-trough 2-3 log2 units.
- Phase rings (DESIGN "never circular"): for recorded time the phase is the hour of death, so there is no circularity: `rings.leave_one_out(y, genes, phase=tod)`
  needs per-donor y: do it inside a script, keep only the `(genes x 12 bins)` matrix (>= 5 per bin) - never write y or tod.
  For the *internal* phase of each donor use `clocksync` host phase (per donor, in memory); same rule.
- Caveat to say: recorded hour of death is not clock time of the person (hospital/agonal), so the loud organs trace body time via the death hour only to the
  extent A270 reads it (R 0.631 vs responsive 0.073). Quiet organs are partly quiet because the day is read less well: panel shows volume, not coupling.

## c. Gain ranked (27 tissues)
- `D.gain_table()` -> 27 peripheral tissues: `S`, `gain`=sqrt(S), `psi`, `z2`, `V`, `coupling`, `n`, `c_ceil`. No per-tissue interval is stored in the A104 table
  (only point estimates; bootstrap intervals exist per tissue in `presentation/output/organs/couplings_fast.csv` columns `log_amp_lo/hi`, log2 relative amplitude).
- Printed: gain fold 9.24 over the 27 (Whole Blood min, GEJ max); solid-tissue span 3.1 fold (skin sun-exposed 1.075 .. GEJ 10.33 in S: S fold is 9.6, gain fold 3.1)
  -> **sqrt S vs S**: the storyline's "3.1-fold" is the fold of the gain (sqrt S) over 25 solid tissues; S itself varies 9.6-fold (25) / 85-fold (27).
- Intervals: use `log_amp_lo/hi` of `couplings_fast.csv` (relative amplitude, geometric-mean-free) if intervals are wanted.

## d. Composition vs gain, ischaemia/RIN, pre-mRNA vs mRNA
- `D.composition()` -> 8 tissues `G` (predicted from composition), `sqrtS` (observed), tests row: rho 0.524, range_pred 1.29, range_obs 2.89 (p_exact 0.098, FAIL as registered).
- `D.attenuation()` -> per tissue (25) `delta`, `lo90`, `hi90` for `isch` and `rin`; pooled: isch +0.010 (-0.018, 0.038), RIN -0.006 (-0.037, 0.026).
- `D.premrna()` -> 23 organs `volume_mrna`, `volume_premrna` (+ `lead_h`, `donors`), pooled estimates (untimed s_T 1.05 [0.98,1.12], lead 0.91 h; timed 1.06 [0.97,1.16]; core 0.99 [0.88,1.11]).
  **No per-organ interval** exists in `organs.csv`; only the pooled slope has an interval. Per-organ intervals would need a donor bootstrap of A548 (not run).

## e. Stromal-vascular vs lymphocyte sharing
- `D.sharing()` -> arm rows with `D` (SV-minus-LY sharing), gene-set medians, calibrated `p_cal` (A283 form): A272 0.277 (matched 0.049, p_cal 0.007; responsive 0.089, 0.014),
  A274 0.152 (0.029, 0.020; -0.003, 0.014), A280 IBDverse 0.413 (0.016, 0.004; 0.048, 0.016), A282 living 0.225 (0.011/0.011), post-mortem 0.261 (0.006/0.007).
  (A283 is not a separate folder: the calibrated numbers are `A276_pairwise_calibration/output/a283/tests.csv`.)
- `D.sharing_atlas()` -> calibrated per-atlas sharing by pair class (SV_SV, SV_X, SV_LY, LY_X, X_X) with matched / responsive medians: a per-atlas dot picture; SV_X - LY_X over 7 atlases averages 0.223.
- `D.sharing_pairs()` -> every cell-type pair (A272 + A274): `klass`, `r_abs`, matched/responsive median and q95 of the same pair: a pair-level cloud (SV_SV 14+23, SV_X 60+92, SV_LY 43+20, LY_X 60+50, LY_LY 31+31) with gene-set q95 as a band.
- Lymphocyte detectability bound (A326), A561-A563: see `A321_lymphocyte_core_blind/output/tests.csv`, `A287_lymphocyte_covariance/output/*.csv`; A561-A563 outputs in `A562_tcell_pattern`, `A563_breast_tcells` (not loaded).
- GC / IEG sharing: `D.classes()` (A275) classes: SV_X clock 0.333 (matched 0.237), gc 0.524, ieg 0.535; LY_X clock 0.172 (matched 0.167), gc 0.390, ieg 0.392.

## f. Fine cell types as small clock faces
- `D.celltypes(organs)` -> per organ/type: `offset_h` (+ 90 % `offset_lo/hi`), `log_gain`, `family`, `donors`, `companion_q05/q95` (5-95 % range of the offset of 100 matched sets), `beyond_companions`; second return value circular SDs.
- Printed: 81 types over lung 28, heart 23, colon 12, kidney 10, liver 8; circular SD of clock offsets lung 1.09 h, heart 0.80, kidney 0.91, liver 0.93, colon 1.58 against companion medians 3.23 / 1.58 / 0.96 / 1.59 / 2.13.
  Beyond companions: colon 1, kidney 1 (2 of 81, chance 6.0).
- Breast, small intestine, adipose, muscle, pancreas: `exploratory/celltype_organ_atlas/output/a442/a442_types.csv` (post hoc companions).
- Bootstrap draws for arcs: `a437_boot.parquet`. Power (A443): `a443_summary.csv` (1 h shift detected in 1.2 %, 2 h 33 %, 3 h 54 % of the 81).
- Storyline says SD 0.4-1.6 h; the A437 table gives 0.80-1.58 (clock) for these five; the 0.4 end is not in these five (check A429 for the other organs).

## g. Person volume with gene sets
- `D.person_volume()` -> (summary, draws). Summary: human fast deaths core 0.714 (matched q95 0.621, responsive q95 0.692), 14 genes 0.765 (0.621 / 0.725); human violent deaths (Hardy 1, 34 donors) core 0.726 (0.618 / 0.714);
  sheep core 0.316 (0.540 / 0.388: not beyond), 14 genes 0.558 (0.512 / 0.428). Draws for the grey dots: dict dataset -> table (`kind` matched/responsive, `leverage`); 800 / 400 / 800 rows.
- Mouse (A406): `exploratory/A400_mouse_person/output/d406_scores.csv` (read E, core, V2 ZT x arm cells 0.263 vs matched q95 0.260, passes; V0 0.607). Not in the loader (null draws there).
- Paired 14-minus-core: `A336.../person_gtex.csv` diff 0.051 (0.020, 0.087) human; sheep 0.222 (0.124, 0.337) (A449 `A385.../c_summary.csv`, `A361.../drops_tests.csv`).
- "A grey band marks what timing alone gives" (A336c): not in a table I found (the 2-h bins result is a sentence: leverage unchanged 0.714); say so rather than draw a band.

## h. Shared volume vs glucocorticoid state
- `D.glucocorticoid()` -> coefficients (A360, std. coefficient with 90 % interval: gc -0.235 [-0.352, -0.109], ieg +0.047, RIN +0.065, ischaemia +0.044, 237 donors), A361 core (gc -0.184 [-0.297, -0.063]),
  and A367 gc: violent deaths +0.225 (34 donors, not powered), `diff_h2_minus_h1` -0.449.
- **The scatter itself (volume against GC state per donor) is per-donor GTEx: NOT available as aggregates and not to be drawn.** Options: binned (>= 5 donors) quantile means would need a script that recomputes the per-donor volume
  (A360 script `A358_A360_gain_sources/scripts`), not run; or draw the coefficient dot plot with gene-set q05 (`A361.../systemic_companions.csv`, matched q05 -0.041, responsive q05 -0.035).
- Needs: `systemic_companions.csv` (matched/responsive gc coefficient draws) for the grey dots behind the blue.

## Disagreements and weak points found
- Whole-blood: gain 0.25 in the map, not "~0": only 4 times below the median tissue.
- "Gain spans 3.1-fold over 25 solid tissues" is the fold of gain (sqrt S); the 9.2-fold with blood and testis is also gain; the own-noise comparison (Fig 3g) uses S (9.6 / 85).
- A548 per-organ intervals missing; A336c "timing alone" band missing; A360 scatter is per-donor (cannot be shown).
- Quiet brain regions: brain's 13 regions occupy 13 of 40 needles; draw them as one system with its own colour or the map reads as "brain is quiet and clustered".
