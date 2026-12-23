# Data map, Figure 3 (written 2026-12-23, loaders run; `figdata.py`, `python figdata.py` prints everything)

Run from `paper/manuscript/figures/`: `import figdata as D`. Sign rule as in Figure 2 (clocksync offsets > 0 = advanced: draw negated).

## a. Coupling against volume, four mammals (hero)
- `tabs, tst, mt, comp, mcomp = D.coupling_volume()`; `tabs, per = D.species_tables()` -> `tabs[species]` (index tissue) with `coupling`, `coupling_lo/hi`,
  `own_amplitude` (the organ's clock volume used for rho in A383/A394), `rel_amplitude`/`log_amp_rel` (+ `log_amp_lo/hi`), `S`, `psi`, `V`, `boundary`; `per[species]` = peripheral tissues (rows with anchor True) used for rho.
  Human `presentation/output/organs/couplings.csv` (group == periphery); baboon `A383.../baboon_fit.csv`; sheep `A378_core_shell_gain/output/sheep_fit_unread.csv`; mouse `A394.../mouse_fit.csv`.
- Reproduced Spearman rho (own_amplitude vs coupling): human 0.745 (26 organs), baboon 0.503 (35), sheep 0.629 (35), mouse 0.476 (16).
- Gene-set rho distributions: `D.rho_distribution(species, per[species])` -> columns family (matched, responsive, a384, core), set, rho (200 sets each; mouse a384 100). q95 recomputed:
  human matched 0.276 / responsive 0.415; baboon 0.452 / 0.502; sheep 0.425 / 0.532; mouse 0.419 / 0.394 (all equal the stored `tests_a383.csv` / `tests_a394.csv`).
  For the *scatter* panels the gene-set reference per set is `comp`/`mcomp` (tissue, coupling, own_amplitude, set): draw the cloud of 200 sets' (volume, coupling) points as faint grey dots, or the loess of each.
- Measurement ceiling (A291): `D.ceiling()` -> per GTEx tissue `c_ceil` (0.937-0.977; median 0.972) = coupling a perfectly locked tissue would read, plus tests (periphery rho observed 0.734, corrected 0.717; brain -0.115/-0.170). The same dashed line is not available for the other species.
- Human curve used on slides: `c = S/(S+D)` at the median own term (presentation/scripts/organs_health.coupling_curve), x = sqrt(S) from `D.gain_table()`.
- Organ-system colour: gtex_system(tissue) / baboon_system(code) in presentation/scripts/_systems.py; there is no sheep mapping in `_systems.py` (needs a small dict for 35 sheep organs) and mouse tissues are not mapped either.
- **Weak points for the claim "each beyond the gene sets":** baboon rho 0.503 sits on the responsive q95 (0.502) and below the matched q95 (0.452)+ margin only 0.05; mouse 0.476 vs 0.419 / 0.394 (p 0.032) is the weakest; the human rho 0.745 is far above (0.276 / 0.415). Honest picture: the grey clouds will overlap the blue diamond for baboon.

## b. Own noise against squared gain (33 baboon organs)
- `b, bt = D.baboon_noise()` -> per organ (index code): `amp` (gain |a|), `psi` (own noise), `amp_corr`, `psi_corr` (animal-corrected), `scatter_h`, `scatter_corr_h` (phase scatter [h]); tests: 14 genes b_t corrected 0.219 (90 % -0.010, 0.420; 33 organs); uncorrected 0.171 (-0.058, 0.373); scatter slope -0.752 (-0.943, -0.549); core b_t 0.295 (-0.016, 0.493; 34 organs).
- Plot: x = amp_corr^2, y = psi_corr (log-log); slope b_t = polyfit(log x, log y). Reference slopes: 0 (drive: own noise independent of gain), 0.5 (damping), 1 (readout scale). Note the slope interval includes 0 and excludes 1 but **also overlaps 0.5 only at the upper end** (0.42): the data sit between 0 and 0.5, closer to 0.
- Organ colour: baboon_system(code).

## c. 109 output programmes
- `c7, tclock, ttab = D.programme_slopes()` -> `c7` 109 rows (passing >= 15 organs): `set`, `b_t`, `b_t_uncorrected`, `scatter_slope`, `core_b_t` (the same for the core loop); clock b_t corrected 0.226 (0.029, 0.508); programmes: q05 0.487, median 0.729, q95 0.988; 0 % at or below the clock.
- Histogram of `c7.b_t` with the clock at 0.226 (interval from `tclock`). Programme sets were drawn matched to the clock genes on peak phase and expression (A407).

## d. Damped driven oscillator: drawn picture only (no data)
- Parameter story from METHOD 3b: fingerprint slopes 0 / 0.5 / 1; data anchor numbers in a: b_t 0.22. No table needed.
- For the within-organ fingerprint (A554 slow deaths: shared rhythm -1.04 log [-1.31, -0.77], own noise -0.02 [-0.25, 0.21], damping prediction 0.50 [0.26, 0.74]): `exploratory/A554_slow_deaths/output/*.csv` (not loaded; look there if a dot-and-interval inset is wanted).

## e. Behavioural shift (clock turns little, outputs follow)
- `s, ps, o = D.nightshift()`: summary (excursion ratio, shift h, 90 % interval): 14 genes 0.561 (0.486, 0.661), +2.68 h (1.83, 3.56); core loop 0.376 (0.321, 0.465), +4.06 h (2.65, 5.72); 11 men; outputs (`o`, 1,587 reference-rhythmic genes): shift 11.65 h, ratio 0.854 (0.498, 1.467). Per-subject (open data) `ps` (shift_h, excursion_ratio).
- Sign: stored shift > 0 = the misaligned clock state is further along its cycle (peaks earlier): the slide `nightshift.py` draws it as `-shift_h`.
- Underlying expression (public: GEO GSE106800, `/mnt/max8tb/data/CoPhaser_data/cancer_circadian/geo/GSE106800`): `D.nightshift_states()` -> per condition (ctl / mis) and sampling time (07:00 pm=0, 19:00 pm=1) mean clock-plane state (complex) of 14 genes and of the core loop, n 12 / 12 / 12 / 11. Per-subject deltas via `A257.deltas`. A phase-ring picture (genes x condition x time) can be drawn from `exploratory/A257_nightshift_muscle/scripts/compute_a257.py` `load()` (y: samples x genes in natural log, smp: subjectid, cond, pm).
- Storyline numbers agree (2.68 / 4.06 h, 0.56 / 0.38, 11.6 h).

## f. Mouse feeding
- `r, f, arms, t297 = D.feeding()`: A322 Manella (liver, WAT, lung): amplitude ratio DF/AL liver 0.712 (0.660, 0.768), WAT 0.319 (0.272, 0.371), lung 0.495 (0.407, 0.588); weights b on the feeding drive 0.844 / 0.652 / 0.371; Q 31.86 (mix rejected).
  Xin data: `A322_conflicting_drives/output/xin/ratios.csv` (liver 0.438 b 0.718; heart 0.589 b 0.233; kidney 0.648 b 0.278; VAT 0.111 b 0.447; Q 185.4); not in the loader.
  **Storyline lists "liver 0.712 / 0.438, WAT 0.319, VAT 0.111, heart 0.589, kidney 0.648": all agree** (two datasets: Manella and Xin).
- A297 (`t297`): removing the feeding rhythm (Greenwell arrhythmic / ad libitum) amplitude 0.724 (0.657, 0.792), shift +1.57 h; additive-cue predictions 0.148 (0.117, 0.181) from Manella and 0.288 (0.274, 0.301) from Xin; night-restricted control 1.037 (0.930, 1.142). Arms table: amplitude per arm and acrophase (`arms`).
- Public raw data: Manella GSE159135, Xin, Greenwell GSE118967 under `/mnt/max8tb/data/CoPhaser_data/cancer_circadian/{manella2021,greenwell2019}` (no clock-gene profile loader written).

## g. Own term 2 psi against shared variance S, 27 GTEx tissues
- `D.own_vs_shared()` -> `S`, `own2psi`, `coupling`, `n` (index tissue, 27). Verified: 2 psi fold 4.60 (the same over 25 solid tissues and over 27); S fold 9.61 over the 25 solid tissues, 85.3 over 27 (blood and testis). Storyline numbers agree.
- Slope of log(own) on log(S) = 0.223 (90 % 0.044, 0.332), labelled "undecided" in `exploratory/A294_floor/output/tests.csv` (H294.2, `signature`); H294.1 departure 0.969 log (2.6-fold) above matched, 10 of 27 tissues above the matched q95.
- Colour: gtex_system(tissue). Log-log scatter, slope reference lines 0 / 0.5 / 1 as in b.

## Disagreements and weak points
- A395: the slope interval [-0.010, 0.420] excludes 1 and includes 0: "drive, not noise" is read from a slope that is not distinguished from 0 or 0.5 at the upper end; core-loop uncorrected b_t 0.313 excludes 0 (0.036-0.506).
- A383: baboon rho at the responsive line; A394 mouse is the least separated; the frame's own-noise law is not replicated in mouse (A397, A425).
- No sheep or mouse organ-system mapping exists.
