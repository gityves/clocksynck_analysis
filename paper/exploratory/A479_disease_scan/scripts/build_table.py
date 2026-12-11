"""A479: build and store a standard table from its builder, then check its clock-gene columns against a twin.

    python build_table.py <name> [--twin <clock-gene table>]

`common.data.save` stamps the rule hash. The twin check compares the common rows (donor, compartment) on the clock genes
the twin holds and prints the maximum absolute difference (expected 0) and the rows only in either table.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import data  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def twin_check(name, pb, twin):
    tw, _ = data.load(twin)
    key = ["donor", "compartment"]
    genes = [g for g in tw.columns if g in pb.columns and g not in key + ["stratum", "n_cells", "depth"]
             and np.issubdtype(tw[g].dtype, np.number)]
    m = pb[key + genes].merge(tw[key + genes], on=key, suffixes=("", "_t"))
    diff = max(float(np.abs(m[g].astype(float) - m[f"{g}_t"].astype(float)).max()) for g in genes) if len(m) else np.nan
    only_new = len(pb) - len(m)
    only_twin = len(tw) - len(m)
    log(f"twin {twin}: {len(m)} common rows, {len(genes)} genes, max |diff| {diff}, rows only in {name} {only_new}, "
        f"only in {twin} {only_twin}")
    return diff


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--twin")
    a = ap.parse_args()
    limit_threads(4)
    t0 = time.time()
    pb, donors = data._builder(a.name).build()
    log(f"{a.name}: built {pb.shape}, {pb.donor.nunique()} donors in {(time.time() - t0) / 60:.1f} min")
    data.save(a.name, pb, donors)
    log(f"{a.name}: saved")
    if a.twin:
        twin_check(a.name, pb, a.twin)


if __name__ == "__main__":
    main()
