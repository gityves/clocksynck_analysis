"""A478 follow-up (user, 2026-12-11): timing and precision of the real-shape null at 200 vs 500 permutations per
replicate, on the C2 design (Xin 2021 NRF vs DRF, anchors heart / kidney / VAT, around the clock).

The simulated data set of replicate r depends only on (seed, r), so the same 30 data sets are read with n_perm 200 and
500. Each count is also run with a second permutation stream (contrast seed + 1000): two runs at one count differ only
by Monte Carlo noise, which measures that count's precision. Per replicate, compartment and axis the p value is kept.

Usage: python shape_null_perm.py <n_perm> <stream 0|1>   -> output/shape_null_perm/p_<n_perm>_<stream>.csv + timing
"""
from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))  # paper/

import clocksync as cs  # noqa: E402
from clocksync import stages as G  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402
from common import data  # noqa: E402

OUT = HERE.parent / "output" / "shape_null_perm"
AXES = {"coupling": "p_star", "volume": "p_log_z2", "noise": "p_log_psi", "offset": "p_offset"}


def main(n_perm: int, stream: int) -> None:
    limit_threads(1)
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    pb, donors = data.load("xin2021")
    ds = cs.Dataset(pb.assign(stratum="all"), anchors=["heart", "kidney", "VAT"], donors=donors)
    lab = donors.arm.astype(str)
    rows, times, orig = [], [], Dataset.contrast

    def record(self, *a, **k):
        if k.get("n_perm", 0) != n_perm:  # the shape null's point-estimate contrast on the real data (n_perm 0)
            return orig(self, *a, **k)
        rep = k["seed"]  # seed + rep with seed 0
        k["seed"] = rep + 1000 * stream
        t0 = time.time()
        r = orig(self, *a, **k)
        times.append(time.time() - t0)
        for comp, x in r.table.iterrows():
            rows.append(dict(rep=rep, compartment=comp, **{ax: float(x[c]) for ax, c in AXES.items()}))
        return r

    Dataset.contrast = record
    t0 = time.time()
    G.shape_null(ds, lab, ("NRF", "DRF"), "around the clock", n_rep=30, n_perm=n_perm, seed=0, n_jobs=1)
    total = time.time() - t0
    pd.DataFrame(rows).to_csv(OUT / f"p_{n_perm}_{stream}.csv", index=False)
    pd.DataFrame([dict(n_perm=n_perm, stream=stream, total_s=round(total, 1), contrast_s=round(sum(times), 1),
                       replicates=len(times))]).to_csv(OUT / f"time_{n_perm}_{stream}.csv", index=False)


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
