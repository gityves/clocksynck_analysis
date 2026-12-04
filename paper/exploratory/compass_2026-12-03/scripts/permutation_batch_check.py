"""SOFTWARE CHECK (2026-12-04, after `reorganization_rule.py`): are stage-4 label permutations calibrated when the two
arms differ in mean expression? Null cohorts only (nothing changes between arms), clock genes only, 12 seeds each:
    batch False   both arms simulated together (same compartment means)
    batch True    arms simulated separately (`reorganization_rule.cohort`): the anchors' per-gene means differ between
                  arms (mesor SD 0.5 per arm), as real arms usually differ in mean expression
Per compartment: the offset difference over the SD of its label-permutation null (est / psd) and over its bootstrap SD
within arms (est / bse); mean z^2 near 1 means calibrated, below 1 too wide.

    python permutation_batch_check.py        (about 3 min with 12 workers)
Output: ../output/reorganization_rule/batch_check.csv
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reorganization_rule as R  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
from test_compass import _genome  # noqa: E402


def nobatch(seed, n=120):
    comps = dict(R.ANCHORS)
    for k, (m, ph) in R.ORGANS.items():
        comps[k] = Compartment(m * np.exp(-1j * ph / R.HOURS), 0.1, mesor_sd=0)
    t, _ = simulate(R.WF, comps, n=n, window_h=(0, 24), seed=seed, depth=2e6)
    ids = sorted(set(t.resection))
    donors = pd.DataFrame({"status": ["case" if i >= n // 2 else "control" for i in range(n)]}, index=ids)
    return _genome(t, seed=seed + 10_000).rename(columns={"resection": "donor"}), donors


def one(seed, batch):
    from clocksync.config import limit_threads
    limit_threads(1)
    warnings.simplefilter("ignore")
    t, d = R.cohort("null", seed) if batch else nobatch(seed)
    tab, pq = R.read(t, d, R.WF, 200, 100, seed)
    tab["organ"] = tab.index.str.startswith("organ")
    return tab.assign(batch=batch, seed=seed, p_qp=pq)


def main():
    out = pd.concat(Parallel(n_jobs=12)(delayed(one)(s, b) for s in range(100, 112) for b in (False, True)))
    out.rename_axis("compartment").reset_index().to_csv(R.OUT / "batch_check.csv", index=False)
    print(out.groupby(["batch", "organ"]).apply(lambda g: pd.Series(dict(
        zp2=((g.est / g.psd) ** 2).mean(), zb2=((g.est / g.bse) ** 2).mean(), ratio=(g.psd / g.bse).median()))).round(2))


if __name__ == "__main__":
    main()
