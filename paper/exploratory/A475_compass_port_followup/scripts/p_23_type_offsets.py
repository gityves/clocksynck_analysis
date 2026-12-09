"""A475 Part 2 row 2.3 (A437): circular SD of the cell-type offsets within an organ, compass per organ with
anchors="auto" on the A429 Census pseudobulks (`pseudobulk_<organ>.parquet`, A429 `table()` filter: types with >= 10
donors, donors with >= 2 rows). The SD is taken over the types the old test used (A437 `a437_types.csv`), with the A429
`circ_sd` (wrapped SD about the circular mean, ddof 1). The companion part of A437 is not a compass readout.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A475_compass_port_followup/scripts/p_23_type_offsets.py [organ ...]
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync.config import limit_threads

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "p23"
ATLAS = HERE.parents[1] / "celltype_organ_atlas"
DEST = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/cells/a429_celltype_map")
ORGANS = ["lung", "colon", "heart", "liver", "kidney"]


def wrap(x):
    return (np.asarray(x, float) + 12) % 24 - 12


def circ_sd(x):
    x = pd.Series(wrap(x)).dropna()
    c = np.angle(np.exp(2j * np.pi * x / 24).mean()) * 24 / (2 * np.pi)
    return float(pd.Series(wrap(x - c)).std())


def main(organs):
    limit_threads(1)
    old = pd.read_csv(ATLAS / "output/a437_types.csv")
    for o in organs:
        pb = pd.read_parquet(DEST / f"pseudobulk_{o}.parquet")
        n = pb.groupby("compartment").donor.nunique()
        pb = pb[pb.compartment.isin(n.index[n >= 10])]
        pb = pb[pb.groupby("donor").compartment.transform("size") >= 2].reset_index(drop=True)
        t0 = time.time()
        print(f"{o}: {pb.shape}, {pb.donor.nunique()} donors, {pb.compartment.nunique()} types", flush=True)
        res = cs.compass(pb, donor="donor", compartment="compartment", stratum="stratum", tissue=o, anchors="auto",
                         sampling="hospital hours", mode="fast", seed=0, n_jobs=1, out_dir=OUT / o, verbose=False)
        (OUT / o).mkdir(parents=True, exist_ok=True)
        (OUT / o / "summary.txt").write_text(res.summary())
        pd.DataFrame([dict(name=f"p23_{o}", seconds=round(time.time() - t0), n_jobs=1)]).to_csv(
            HERE.parent / "output/timing_p2.csv", mode="a", header=False, index=False)
        print(o, "done", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or ORGANS)
