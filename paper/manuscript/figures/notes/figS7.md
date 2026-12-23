# Notes, Figure S7 (2026-12-23)
`figS7.py`; every value from an output table (paths in the docstring). Panels: a coherence per cancer (cancer cells vs fibroblasts), b purified coupling and classes, c robustness of the coherence deficit,
d label purity (A423), e nulls (proliferation, lineage, division history, hypoxia, mTORC1, Wnt), f bulk against single-cell coherence (A448), g cell lines per lineage (A529), h one-axis shape of the lines, i pre-mRNA lead (A532), j outputs (A488, A491, A523).

## Not drawn
- Copy-number dosage (A531), PC follower screen (A498), mouse outputs (A496, FAIL), A446 / A490 / A499 (not decided), A522 / A525 (bulk against classes), amplitude-profile robustness (A460 stage 3), E3 flips under LR' (A510): tables exist (`A510_stage1_lr/output/detached_changes*.csv`, `A460_shape_robustness/output/cancer`), none drawn.
- Per-patient pictures behind the lines (phase rings of `A529_cell_lines/output/units/*.parquet`): not built.

## Findings to check
- Panel i (pre-mRNA lead, weak point): the lead of the cancer lines (0.61 h, 0.43-0.80) lies inside the 5th-95th percentile of expression-matched gene sets (about -6 to +8 h; `A532.../companion_summary.csv`); the paper's claim rests on the split estimator's own bootstrap and on the static-state simulation (10-14 % pass), not on gene-set calibration. Skin (2.04 h) is also inside the band. A reader will see this; the band is wide because few lines per set are informative.
- Panel j: the cancer cells follow the patient's time (0.253) no more than their companions' 95th percentile allows (0.231): beyond by 0.02; fibroblast patient's time 0.302 vs 0.291. The "own clock" lead (0.250 vs q95 0.111) is the clear one. The independent breast replication fails (0.118 vs 0.236) and its fibroblast control also fails (A523): cite as not interpretable.
- Panel g: the per-lineage matched / responsive q95 (0.23-0.54) are far above the pooled q95 (0.023): per lineage only 6 of 19 lineages are beyond both families (filled diamonds); Liver and Bladder have C < 0 (axis starts at -0.3). Lines were harvested at unrelated times, so a snapshot cannot prove a running clock.
- Panel b: classes are the registered A513 ones; BLCA has no class (not in `classes.csv`), HNSC is not readable. The compass upper bound (`e3_hi`) and the purified 90 % interval are from different hosts (ESCA 0.364 vs 0.208), as the storyline says.
- Panel a: LUAD / lung mixed carry the provisional lung status (gap 12). The matched-q95 of A447 (0.28-0.47 per cancer) differs from the pooled A441 q95 in panel c (0.015); both are right, per-cancer vs pooled null.
- Panel c uses A441 (matched q95 0.015, 0.025, 0.032 for cancer cells; 0.110 for the core loop), not the A447 pooled q95 (0.043).
- Panel d: the second row (purified halves of LUAD, THCA, KIRC) is drawn only to show what was dropped (A463c); do not read it as a result.
- Panel f: n of cancer types 14 (cancer cells) and 11 (fibroblasts); both intervals include 0.

## Review
An independent agent read the PNG. Applied: cancer names on panel b, the myeloid / lymphoid colours and the dashed threshold in the legend, negative C shown in g, removed the y label of h, shorter labels in j.
Not applied: grouping labels in j, re-ordering of d / f to remove dead space.
