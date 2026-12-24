"""A609, POST HOC: power of the registered reading at the gains found in the scored data (the power check used the larger link of A583).

    python posthoc_power.py [--jobs 10]      # ../output/posthoc_power.csv
"""
import argparse
from multiprocessing import Pool

import numpy as np
import pandas as pd
from a609 import GROUPS, M, OUT, Z, load
from clocksync.config import limit_threads

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=10)
    a = ap.parse_args()
    limit_threads(4)
    seen, rows = pd.read_csv(OUT / "a609.csv").query("axes == 10").set_index("group"), []
    for g in GROUPS:
        R = Z.prepare(load(g, M.AXES, 1))
        n = np.array([len(r["donor"]) for r in R], float)
        n /= n.sum()
        s = [np.mean(np.abs(r["x"]) ** 2) for r in R]
        shared = seen.shared_trace[g] / sum(v * Z.tr(np.cov(Z.vec(r["h"]), bias=True)) / k for v, r, k in zip(n, R, s))      # outputs per unit of h as measured
        own = seen.gain[g]
        slim = [{k: v for k, v in r.items() if k not in ("x", "q", "h", "qh", "y")} for r in R]
        with Pool(a.jobs) as pl:
            for j, truth in enumerate(("clock", "line", "line 45")):
                S = pl.map(Z._one, [(slim, truth, 50000 + 1000 * j + i, own, float(shared)) for i in range(100)], chunksize=5)
                rows.append(dict(group=g, truth=truth, gain_own=own, gain_shared=float(shared), called=np.mean([v[0] for v in S]), det_median=np.median([v[1] for v in S]), det_sd=np.std([v[1] for v in S]),
                                 circularity=np.median([v[2] for v in S]), det_seen=seen.det[g], circularity_seen=seen.circularity[g]))
                print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "posthoc_power.csv", index=False)
