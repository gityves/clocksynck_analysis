"""Audit check C1: how many failed gene-set fits make a family's 95th percentile infinite (every call blocked), and
when is that flagged? Pure arithmetic on compass's own helpers (`_q95`, `_failed_flag`, `shared_time`'s quantile).

    python check_q95.py   ->  output/q95_failures.csv
"""

import numpy as np
import pandas as pd

from common import OUT
import importlib

C = importlib.import_module("clocksync.compass")

rows = []
for n_sets in (20, 200):  # fast and paper mode
    for n_fail in range(0, 13):
        if n_fail > n_sets:
            continue
        v = [1.0] * (n_sets - n_fail) + [np.inf] * n_fail
        flags = []
        C._failed_flag(flags, "comparison", {"matched": (n_fail, n_sets)}, "the comparison")
        z = np.array(v)
        rows.append(dict(n_sets=n_sets, n_failed=n_fail, share=n_fail / n_sets,
                         compass_q95=C._q95(v),  # stages 4, exposure, arrangement, D_rho, person volume
                         shared_time_q95=float(np.quantile(z, 0.95)),  # `_core.shared.shared_time` (stage 3)
                         flagged=bool(flags),
                         stage3_flagged=bool(n_fail > C.FAILED_WARN * n_sets)))
tab = pd.DataFrame(rows)
tab.to_csv(OUT / "q95_failures.csv", index=False)
print(tab[(tab.n_failed <= 2) | (tab.n_sets == 200)].to_string(index=False))
