| stage | fast, 1 worker (s) | fast, 3 workers (s) | paper, CPU (h) | paper basis | `n_jobs` |
|---|---|---|---|---|---|
| inputs, anchors | 15 | 14 | 0.00 | measured | no |
| stage 1: pattern, iota | 13 | 14 | 0.03 | measured | no |
| stage 2: gate | 55 | 54 | 0.08 | measured | no |
| stage 2: gate on the gene sets | 2,324 | 772 | 32.1 | calibrated | yes |
| stage 3: reading, shared time, gene noise, contamination | 64 | 57 | 0.2 | fast + delta | no, gene sets only |
| stage 4: contrast | 356 | 347 | 0.2 | fast + delta | no |
| stage 4: contrast on the gene sets | 1,122 | 377 | 7.1 | calibrated | yes |
| stage 4: detection limits | 243 | 83 | 0.1 | fast + delta | re-reads only |
| stage 4: arrangement | 651 | 647 | 5.7 | fast x ratio | no |
| stage 4: bracket, core loop | 141 | 135 | 0.09 | fast + delta | no |
| stage 4: real-shape null | — | — | 2.6 | model | yes |
| stage 5, finish | 0 | 0 | 0.00 | as fast | no |
| **total** | 4,983 | 2,500 | 48.2 |  |  |
| if 3 compartments are called: bracket and core-loop bootstraps (not in the profile) | 149 (model) | — | 0.5 | model | bracket only |

Peak resident memory (process tree): fast 1 worker 0.38 GB, fast 3 workers 1.17 GB, paper through stage 2 0.41 GB.
