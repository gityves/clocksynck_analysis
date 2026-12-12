# A479: friction points and design questions for the user

Collected during the autonomous run of 2026-12-11/12 (prompt `docs/prompts/compass_disease_scan_2026-12-11.md`).
Each item: what was seen, what was done, what needs a decision. Bugs fixed are listed for the record; no scientific
default (gate, anchor rule, tiers, thresholds, K11 rules) was changed.

## Decisions taken before scoring that you may want to revisit (design, not results)

1. **TAURUS stratum.** The prompt proposed `stratum` = endoscopy. Biopsies of one endoscopy share the hour, so
   per-endoscopy intercepts remove the shared time itself: power run clock share 0.12, and on the permuted labels the
   arm gate failed. Registered instead: stratum = gut site, `person="patient"` (permutations within a patient).
   Gate then clock-specific (pairing z 89.8 vs matched 43.9). **Question:** should compass warn when strata are nested
   in persons (a stratum = one person's units)? It is an easy trap.
2. **Body-wide d* is not a primary.** It is the median d* over every estimable compartment, lymphocytes included; their
   d* sits at 0 with a tight null, so its detection limit (0.085-0.19 here) partly reflects compartments without a
   shared time. **Question:** restrict the body statistics to compartments that share the host's time (stage 3), or
   keep and document?
3. **Heart strata.** The 10x v2 assay holds controls only, so only the v3 stratum crosses the arms: DCM 50 vs 12,
   myocarditis 11 vs 11 matched, DCM vs healthy 50 vs 10. A pooled-assay cross-study variant (35 vs 35 matched;
   assay and study = arm) is descriptive only. **Question:** is any heart contrast worth a better-procured cohort?
4. **MASLD fibrosis map** (fixed in `scan.py` before scoring): F0-1 = 0.5, F0-2 (not MASH) = 1, F2-3 = 2.5,
   cirrhosis = 4. Age missing for 90 of 106 patients: MASLD runs without covariates.
5. **1:1 matching discards most controls.** Crohn's inflamed vs healthy: 307 donors -> 65 vs 65 after age matching
   (177 controls unused). The all-Crohn's contrast (117 vs 117) was better powered (secretory / stem d* limits
   0.22-0.23 at the scan Holm level) but you chose inflamed vs healthy. **Question:** add k:1 matching (or weights) to
   compass so unbalanced designs keep power?
6. **IBDverse sparse anchors** (you chose `auto`): colonocyte (7 / 9 donors in the matched arms) and endothelial (7 / 3)
   are anchors but not estimable as targets. Reported, not changed (COMPASS_GAPS 1.6 stays open).

## Bugs fixed (each with a test; full suite passed)

7. `_arm_noise` crashed when matching left an arm below `min_donors` (HLCA fibrotic: age and sex missing for 76 of 97
   donors; matching kept 3 vs 3). Now NaN (clocksync eaeb7b1). Compass matched silently on a covariate missing for
   most donors: **Question:** should it report how many donors carry each covariate and refuse to match when matching
   leaves < `min_donors` per arm?
8. Arm gates required every anchor in every arm (Natri: basal in 2 control lungs made the control gate an error). Each
   arm is now gated on the anchors it has, the missing ones named (c55dbca).
9. Real-shape null: a boundary compartment pushed the simulated Poisson rate past numpy's limit (MASLD D2, "lam value
   too large", after 11 min). Rate capped at 1e15 (f16bbfd).

## Friction a new user would meet

10. `power_only`: when the permuted labels make an arm's gate fail, every compartment reads "not estimable" and no
    limit is printed, although the true arms pass.
11. Pairs on a table with > 2 compartments go to the joint-model route, which has no power note; the absolute paired
    route per class needs one two-compartment run per pair (done here: `taurus_pair_<class>`). A `pairs_by` option
    (COMPASS_GAPS 1.4) would remove this.
12. Gut pairs: two of six series (GSE208303, GSE95095) fail the paired gate; same-segment pairs are few (GSE193677: 31
    of 454), so the same-segment sensitivity is weak.

## After scoring (2026-12-12)

13. **Caliper companions are unreadable in small designs.** 1:1 matching within 0.2 SD left 4-24 donors per arm
    (islets 4 / 4 and ia_crohn 6 / 6 fail their arm gates; myocarditis and CKD 5 / 5). The registered rule (A478 E1)
    then gives nothing to compare. **Question:** require a minimum arm size for the companion, or stratify on the
    covariate (age bands) instead of a caliper when n is small?
14. **Heart myocarditis endothelial "up" (+1.23 log z2, beats the gene sets; A165 +1.14) carries a residual age
    imbalance (SMD 0.38) and the companion cannot be read.** Worth a better-balanced cohort, or report as is?
15. **P1 rests on a host that is not clock-specific** (ileum anchors are epithelial sub-states). The interval excludes
    a knockout-sized coupling change of the shared structure; whether to word it as the clock's is your call.
16. **Two equivalence conventions.** compass's own word ("equivalent": TOST at 90 % against its margins, coupling 0.1,
    offset 1 h) and the registered reading (95 % interval within the yardsticks, coupling 0.32, offset 1 h) differ on
    the TAURUS fibroblast offset (compass "equivalent", registered "undecided": interval -1.03 h). Which should the
    paper use?
17. **Power note vs scored limits.** The scored runs' detectable changes differ from the blind power note (e.g.
    TAURUS mural coupling 0.51 scored vs 0.31 power note at the same level), because the scored limit is computed
    on the true arms' own spreads. The power note was the registration basis; worth documenting in compass.
18. **Exposure slopes.** The slope sd that compass returns is not a calibrated interval (TAURUS endothelial coupling:
    +-1.96 sd excludes 0 at permutation p 0.60); `report.csv` gives no interval for exposure rows. Should compass drop
    the sd or bootstrap the slope?
