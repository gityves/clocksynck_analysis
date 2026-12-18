"""A514: write the genome-wide A387 cohort tables and the check against the 14-gene tables (counts only, no statistic).

    python build_tables.py [--jobs 4] [--studies S1,S2]   (long: RUN_CAP_GB=30 paper/common/run.sh build_tables.py)

Output: output/tables/<study>.parquet, output/tables/check.csv (rows, donors, compartments, gene columns; (a) rows equal
those of `a387.cohort_table`, (b) max |count difference| of the 14 clock genes, (c) n_cells and depth equal, error).
"""
from __future__ import annotations

import argparse
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import tables as T

OUT = Path(__file__).resolve().parents[1] / "output" / "tables"


def one(study):
    t0 = time.time()
    row = dict(study=study, error="")
    try:
        pb14 = T.cohort_table(study)
        if pb14 is None or not len(pb14):
            return {**row, "error": "14-gene table not built (a387.cohort_table returned None)"}
        G = T.cohort_table_genome(study, pb14)
        k = ["donor", "compartment"]
        m = pb14.merge(G, on=k, how="outer", suffixes=("_14", "_g"), indicator=True)
        both = m[m._merge == "both"]
        clock = [c for c in pb14.columns if c not in T.META]
        d = max([float(np.abs(both[f"{c}_14"] - both[f"{c}_g"]).max()) for c in clock if f"{c}_g" in m] or [np.nan])
        for c in clock:
            if c not in G:
                d = np.inf
        nums = G.drop(columns=T.META)
        out = G.copy()
        if np.allclose(nums.to_numpy(), np.round(nums.to_numpy())):
            out[nums.columns] = nums.round().astype(np.int64)
        out.to_parquet(OUT / f"{study}.parquet", compression="zstd", index=False)
        row.update(rows=len(G), rows_14=len(pb14), donors=G.donor.nunique(), compartments=G.compartment.nunique(),
                   genes=nums.shape[1], only_14=int((m._merge == "left_only").sum()), only_genome=int((m._merge == "right_only").sum()),
                   a_rows_equal=bool((m._merge == "both").all()), b_clock_max_abs_diff=d,
                   c_ncells_equal=bool((both.n_cells_14 == both.n_cells_g).all()),
                   c_depth_max_abs_diff=float(np.abs(both.depth_14 - both.depth_g).max()),
                   stratum_equal=bool((both.stratum_14 == both.stratum_g).all()))
        row["pass_all"] = bool(row["a_rows_equal"] and d == 0 and row["c_ncells_equal"] and row["c_depth_max_abs_diff"] == 0
                               and row["stratum_equal"])
    except Exception as e:  # noqa: BLE001
        row["error"] = f"{type(e).__name__}: {e}"[:300]
        traceback.print_exc()
    row["seconds"] = round(time.time() - t0)
    print(time.strftime("%F %T"), row, flush=True)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--studies", default="")
    a = ap.parse_args()
    assert a.jobs <= 4
    OUT.mkdir(parents=True, exist_ok=True)
    studies = a.studies.split(",") if a.studies else T.M.cohort_list(False)
    rows = Parallel(n_jobs=a.jobs)(delayed(one)(s) for s in studies)
    f = OUT / ("check.csv" if not a.studies else "check_partial.csv")
    pd.DataFrame(rows).to_csv(f, index=False)
    print(pd.DataFrame(rows).drop(columns="error").to_string(), flush=True)


if __name__ == "__main__":
    main()
