# Data map for Figure 4 (written 2026-12-23 for the main session). Paths relative to `paper/`. All numbers printed by loaders run today.

## A. Per-sample tables for the phase rings (`paper/manuscript/figures/fetal_samples.py`, run, 16 s, 1 thread)
```python
import sys; sys.path.insert(0, "paper/manuscript/figures"); import rings
from fetal_samples import unit            # y: samples x genes (log fractions, scored covariates removed), obs: donor/cohort/age/block
y, obs = unit("adrenal_blind")
prof, genes, peak = rings.leave_one_out(y.to_numpy(), list(y.columns), strata=obs.block, n_bins=12)
```
`unit()` reuses the scoring scripts' own `load`, rows and covariate design (`common.development.adjust`: gene-by-gene residual on cohort block + age polynomial / stage + sex), then log fractions centred within `obs.block`. So the plane is the one the scored C saw. Public data: per-sample points allowed.

| unit | samples | genes | blocks | what (scored as) |
|---|---|---|---|---|
| adrenal_blind | 32 | 14 | 1 | del Valle 2023, whole adrenal, stage + sex out (A328 dv:all) |
| adrenal_blind_core | 32 | 11 | 1 | same, core loop (no PER1, PER2, NR1D1) |
| adrenal_all | 46 | 14 | 8 | pooled open cohorts, quadratic age (A242 all) |
| adrenal_early / adrenal_late | 25 / 19 | 14 | 5 / 7 | < 12 wpc / >= 12 wpc (A242) |
| adrenal_schroder | 13 | 14 | 3 | other laboratory (batches as blocks) |
| cortex / medulla | 34 / 30 | 14 | 6 | single-cell class pseudobulks (A244) |
| lung / liver / heart / kidney | 38 / 35 / 72 / 53 | 14 | 5 / 3 / 8 / 7 | A243 pooled fetal organs, cohort + age^2 |
| brain_prenatal / brain_postnatal / brain_infant_child / brain_adult | 20 / 32 / 13 / 19 | **12** | 1 | Kang arrays, brain mean; waveform without PER3, NR1D1 |
| forebrain_prenatal / forebrain_postnatal / hindbrain_postnatal | 32 / 21 / 25 | 14 | 1 | Cardoso-Moreira bulk (A237) |
| heart_postnatal / kidney_postnatal / liver_postnatal | 10 / 9 / 12 | 14 | 1 | postnatal controls (A237) |

Caveats: (1) postnatal controls have 9-12 samples: use `n_bins=6, min_n=3` (12 bins leave empty bins, NaN). (2) Adult reference rings: GTEx is controlled access, per-donor never; for a "same plane, adult" panel use the postnatal Cardoso rows (heart/kidney/liver/forebrain/hindbrain) or the bins of >= 5 donors only; the adult waveform itself is `clocksync.gtex()` (peaks: ARNTL 21.0 h, CLOCK 19.9, NPAS2 21.6, PER1 8.5, PER2 11.7, PER3 9.7, CRY1 17.9, CRY2 15.0, NR1D1 3.6, NR1D2 6.8, DBP 8.5, RORA 18.3, TEF 9.2, CIART 7.9). There is no adult adrenal table outside GTEx. (3) A crude ring-agreement score (mean over genes of the correlation of the leave-one-out profile with the waveform, best common shift; NOT a scored statistic, illustration check only) printed: adrenal_blind 0.42, adrenal_all 0.29, cortex 0.38, medulla 0.12, lung 0.56, liver 0.38, heart 0.21, kidney 0.20, brain_postnatal 0.39 (small-n units unreliable). Heart and kidney are not zero (0.2): rings are never exactly grey with 14 genes; judge by contrast with adrenal / lung, and do not state a score in the figure.
(4) Single-cell and other loaders: `unit("cortex")` calls A244 `load()` (prep tables under exploratory/A244_fetal_adrenal_classes/output).

## B. Coherence C and companions (all `exploratory/...output/l1.csv`, row = `test`; columns `C, p, matched_q95, responsive_q95, matched_pct, responsive_pct, logo_min, logo_max, clock_specific, n`)
One-liner: `pd.read_csv(f"exploratory/{d}/output/l1.csv").set_index("test").loc[t, ["n","C","p","matched_q95","responsive_q95","clock_specific"]]`. The null dots (200 matched + 200 responsive companion values per test) are NOT stored in l1.csv; only q95 and percentile. For `pf.null_strip` dots: `l2_pseudo.csv` has only L2; raw companion C values are recomputed by `common.development.l1_test` (about 1 min per test with 1 thread, rerun if dots are wanted; otherwise draw q95 ticks as the slide scripts do).

| panel content | file, test | n | C | p | matched q95 | responsive q95 | logo range |
|---|---|---|---|---|---|---|---|
| blind adrenal, 14 genes (A328) | A328_fetal_running_loop/score_a/l1.csv `dv:all` | 32 | 0.592 | 0.0021 | 0.381 | 0.408 | 0.492-0.786 |
| blind adrenal, core loop | `dv:core` | 32 | 0.803 | 0.0002 | 0.470 | 0.605 | 0.683-0.841 |
| adrenal early / late of del Valle | `dv:early`, `dv:late` | 16 / 16 | 0.645 / 0.450 | 0.0016 / 0.025 | 0.422 / 0.409 | 0.448 / 0.363 | |
| pooled adrenals (A242) all / early / late | A242_fetal_adrenal_replication/l1.csv | 46 / 25 / 19 | 0.750 / 0.732 / 0.552 | 0.0006 / 0.0007 / 0.022 | 0.307 / 0.355 / 0.409 | 0.418 / 0.363 / 0.420 | |
| other laboratory (Schroder) | same, `schroder` | 13 | 0.651 | 0.0024 | 0.371 | 0.396 | 0.380-0.854 |
| cortex / medulla / stroma (A244) | A244_fetal_adrenal_classes/l1.csv | 34 / 30 / 33 | 0.608 / -0.048 / 0.322 | 0.0038 / 0.41 / 0.079 | 0.300 / 0.403 / 0.391 | 0.451 / 0.395 / 0.402 | |
| lung (A243) | A243_fetal_organs_pooled/output/l1.csv `lung:all` | 38 | 0.530 | 0.0087 | 0.396 | 0.429 | 0.439-0.635 |
| liver | `liver:all` | 35 | 0.583 | 0.0062 | 0.460 | 0.398 | 0.499-0.658 |
| heart | `heart:all` | 72 | 0.032 | 0.33 | 0.360 | 0.269 | |
| kidney | `kidney:all` | 53 | 0.017 | 0.44 | 0.413 | 0.246 | |
| prenatal brain (A239) | A239_fetal_brain/l1.csv `brain_mean:prenatal` | 20 | -0.166 | 0.58 | 0.567 | 0.487 | |
| brain by window (A239) | prenatal / pcw13-22 / infant+child / adult / postnatal | 20 / 14 / 13 / 19 / 32 | -0.166 / 0.047 / 0.735 / 0.662 / 0.756 | 0.58 / 0.41 / 0.0029 / 0.0074 / 0.0003 | q95 matched 0.567 / 0.518 / 0.489 / 0.503 / 0.486 | | |
| gonad endothelium (A238) | A238_fetal_gonad/l1.csv `endothelial:all` | 24 | 0.523 | 0.014 | 0.377 | 0.401 | Holm 0.056 per storyline (verdicts.csv) |
| fetal forebrain, hindbrain, heart, kidney, liver per window (A237) | A237_fetal_organs/l1.csv | | e.g. forebrain 4-20wpc 0.339 (not clock-specific); forebrain 4-20wpc rqn 0.605 (clock-specific, RQN covariate) | | | | |
| postnatal controls (A237) | `<organ>:postnatal` | 21 forebrain, 25 hindbrain, 10 heart, 9 kidney, 12 liver | 0.539, 0.828, 0.841, 0.708, 0.714 | | all PASS (clock_specific True) | | |
Verdict tables: A243 `verdicts.csv` (Holm lung 0.026, liver 0.025, heart 0.658, kidney 0.658), A244 `verdicts_a244.csv` (cortex Holm 0.0076, medulla fail), A242 `verdicts.csv` (late PASS, schroder PASS, early PASS), A328 `score_a/verdicts.csv` (H328.1, H328.2 PASS), A239 `verdicts.csv`.
**Brain caveat:** prenatal brain is -0.166 with n 20 over 12 genes, but its matched q95 is 0.567 (wide): weak power; a window panel must show the q95 band. A332 D4 (`exploratory/two_axis_map/output/d4_development.csv`, columns `dataset, organ, bin, n, C, p, log_V_ratio, clock_percentile`) gives Kang prenatal >= 12 wpc n 19 C -0.234, birth-12y 0.735, >= 13 y 0.662, and Cardoso hindbrain / forebrain / kidney / heart / liver bins. Its prenatal bin differs from A239's 13-22 pcw (correction in results_preliminary).

## C. Detection bounds of the negatives (what would have been seen)
- `A243_fetal_organs_pooled/output/feasibility_passrates.csv` (`test, setting` in {a1, a0.75, a0.5, shuffled}, `pass_rate, median_stat, stat_q05`): heart:all pass 1.0 at 0.75, **0.800 at 0.5** (median C 0.405 at half); kidney:all 0.995 at 0.75, 0.25 at 0.5 (median C 0.307 at half; 0.684 at 0.75). Adult-size median C: heart 0.830, kidney 0.896.
- `position_in_adult.csv` (`test, setting, fetal_C, adult_median_C, pct_adult_at_or_below`): fetal C against the subsampled adult distribution (heart 0.032 vs adult 0.830; 0th percentile).
- `A240_fetal_amplitude/output/bound.csv` (`label, n, pass_rate_full, a80, a50, a_excl`): fraction of the adult clock the readout excludes, e.g. `heart:4-20wpc` a_excl 0.35, `liver:4-20wpc` 0.75, `heart:13-20wpc` 0.5. Storyline says heart excludes half, kidney three quarters. A243 passrates agree (heart 0.800 at 0.5, kidney 0.995 at 0.75). A240 `bound.csv` (4-20wpc readouts, n 34 / 27) gives a_excl heart 0.35 and kidney 0.35 (a80 0.75, a50 0.5 / 0.75): a different, smaller readout; quote A243 as the storyline does.
- Adrenal cortex/medulla adult expectation: `A244.../position.csv` (adult_median cortex 0.848, medulla 0.805; percentile of fetal C among adult subsamples cortex 100, medulla 0) and `feasibility_passrates.csv`.
- A535 organised variance vs adult size (`A535_fetal_organised/output/calls.csv`; `R1, p1_bh, adult_pooled_q05/q50/q95, call`): lung 0.689 and adrenal 0.520 "adult size"; heart -0.068, kidney 0.127, liver 0.303 "not detected" (adult median 0.52).

## D. Shape, composition, liver
- iota (A340): `A340_fetal_geometry/output/score/verdicts.csv`; `iota, iota_lo, iota_hi, line_q05, daily_q05/q95, noclock_q05/q95, holm`: del Valle 14 genes 0.414 (0.255-0.706; line q05 0.974; daily 0.127-0.369; no-clock 0.561-0.834), core 0.555, liver 0.677. A line would be >= 0.974; 'daily clock at 0.75' 0.13-0.37 (adrenal observed 0.41 sits just above, note this); no clock 0.56-0.83.
- Composition (A438): `A438_fetal_composition/output/score/iota.csv` (`variant` unadj/primary/s1/s2/s3). Adrenal 14 genes iota unadj 0.414 -> primary 0.083 (0.075-0.632) (s2 0.550, s3 0.421, s1 0.166): the primary adjustment changes iota a lot; the covariation C was robust (0.592 -> 0.584; the C-by-composition table is in `A438_fetal_composition/output/power/` and `results_preliminary.md` A438; not read here). Core 0.555 -> 0.472. Liver 0.677 -> 0.684.
- Liver LR' (A516): `A516_fetal_liver/output/calls.csv` (`variant, n, LR, p_LR, beats_gene_sets, LR_matched_q95, LR_responsive_q95`): reference 0.0025, primary 0.0085, s2 0.0080, s1 0.0080, s3 0.0070; all clock-shaped, beats gene sets True. Reference LR' 8.95 vs matched q95 4.24, responsive q95 7.25.
- LR' per organ (A502): `A502_fetal_likelihood/output/tests.csv`: adrenal C 0.592 p_LR 0.0005, call_LR2 True; lung True (p2_adj 0.020); liver C 0.490 (p 0.030, call_C True) call_LR2 False (p2_adj 0.063); heart, kidney False. `stage1.csv` same set with `R1`, `p1_bh`.

## E. Lung / signal layer
A307: `A307_fetal_gc_pattern/output/tests.csv` (`organ, statistic (W/L), value, null_q95, matched_q95, matched_pct, clock_specific`): cortex W 0.083 (97+ pct 98.5, q95 0.072) pass; lung W 0.076 (97.0), L 0.204 (100); liver neither (W 0.037, 81.5). Companion dots: `companions.csv` (`organ, statistic, set, value`, 200 sets per statistic: usable directly for `null_strip`).

## F. Slide scripts as drawing references
`paper/presentation/scripts/{development,fetal_clock,fetal_adrenal_regions,fetal_signal}.py` contain working loaders (`covariation()` in development.py assembles human + mouse C with q95 and adult-size diamonds; fetal_clock `covariation()` adds core loop rows).

## G. Disagreements with the storyline / things to watch
- A242: 46 pooled + Schroder 13 = 59 (the storyline's count). `late` 19 + `early` 25 = 44, not 46 (not explained here; the `all` row has 46 with no age cut).
- Storyline: kidney "three quarters excluded", heart "half": consistent with A243 passrates (heart 0.800 at 0.5; kidney 0.995 at 0.75, 0.25 at 0.5). A240 `bound.csv` gives smaller a_excl for the heart 4-20wpc readout (0.35).
- Lung "A243 C 0.530; LR' BH p 0.020" ok; liver has C 0.583 in A243 (n 35) but A502's liver n is 41 with C 0.490 (different readout: A502 uses all A243 liver libraries n 41, vs l1 `liver:all` n 35). Quote the right one with its n.
- Prenatal brain (12 genes, n 20) has matched q95 0.567, higher than other units' about 0.3-0.46: the design has little power; show the q95 on the brain-window panel.

## H. Companion values (written 2026-12-23, `fig4_null.py`)
`data/fig4_null.csv` (test, family matched|responsive, set 0-199, C) and `data/fig4_C.csv` (test, n, C, p, q95s, half_size_C/q05, three_quarter_C/q05, recomputed values, ok) for lung:all, liver:all, heart:all, kidney:all, dv:all, dv:core, dv:early, dv:late, all, early, late, schroder (A242), cortex, medulla. Recomputed with the scoring scripts' seeds (`[seed, 1, test index, family]`) and functions: C, matched q95 and responsive q95 equal the stored l1.csv values to 1e-6 for all 14 tests (ok True). Half-size C / q05 come from each amendment's feasibility / power table (median C of adult subsamples at the same design, and its 5th percentile). Tests `all, early, late` here are A242 (adrenal); unique test names in the csv.
