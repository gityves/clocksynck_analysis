# A512 audit outputs (A403 / A403c / A426 / A427 P5 after the lung de-duplication)

Written by `scripts/compare.py`. "Before" = the pre-erratum output CSVs of the original runs; "after" = the same scripts run with
`A401_OUT_SUFFIX=_a512` (same statistics, seeds and settings; pool = `a401.pool_sources` with the fixed `dedup`).

| file | content |
|---|---|
| `compare.csv` | long table, one row per section x item x metric: `section`, `item` (hypothesis label), key columns (`adjusted`, `host`, `loudness`, `readout`, `target`, `cancer`), `metric`, `before`, `after`, `delta` (numeric metrics), `source_before`, `source_after` |
| `pool_counts.csv` | patients per cancer in the pool before (snapshot `power/counts.csv`) / removed (`dedup_erratum/pool/pool_diff.csv`) / after, and patients with a host in the A403c C1 table before / after |
| `p5_per_readout.csv`, `p5_per_cancer.csv` | A427 P5 recomputed with `a427.p5_readouts` + `a427.analyse` (REML, HKSJ) from `a403c_a512/c2.csv` and `a426_a512/score/per_cancer.csv`; same columns as A427 `per_readout.csv` / `per_cancer.csv` (Holm there is over P5 alone here, use `p_hksj`) |

Sections of `compare.csv`: A403 tests (`a403_tests.csv`, adjusted and unadjusted, 4 readouts: H403.1 immune_hot, H403.2 prolif, tnk_share and
myeloid_share descriptive; slope, p, Holm, matched / responsive companion median, q05, q95), A403 per cancer, A404 tests (H404.1 / H404.2 coupling,
q95: the q95 / medians come from the power stage, which is not rerun, so they are identical), A403c C2 (raw and phase-free loudness, pooled and per
cancer, with companions) and C1, A426 H426.1 (slope, null SD, p, companion median / q05), A426 per cancer (pooled row = bootstrap 90 % interval `lo90`,
`hi90`; patients per cancer), A426 descriptive, A426 combination with A403c, A427 P5 (pooled, 95 % interval, prediction interval `pi_lo` / `pi_hi`, I2) and its per-cancer rows.

Sources before: `A401_cancer_timekeeping/output/{score_a403_a405,a403c,a426/score}/`, `A427_cancer_meta/output/{per_readout,per_cancer}.csv`.
Sources after: `A401_cancer_timekeeping/output/{score_a403_a405_a512,a403c_a512,a426_a512/score}/`.
A426 replication candidates removed by the origin-key rule: `a426_a512/score/origin_removed.csv`.
