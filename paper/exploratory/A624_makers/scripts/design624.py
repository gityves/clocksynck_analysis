"""A624, choice of the estimator of H624.3 on planted programmes (exchanged states, seeds from 1000; no real link is read), before scoring.

    python design624.py [--jobs 6] [--runs 24]      # ../output/design.csv
"""
import argparse
import itertools
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import daily as D  # noqa: E402
import power624 as Q  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

CASES = [(.3, 0.0), (.3, .3), (.3, .5), (.6, .2)]                                      # gene part, cell-type part; the organ has the rest


def go(job):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    seed, (G, C) = job
    P, A, Kp = Q.Z["P"], Q.Z["A"], Q.Z["Kp"]
    Q.plant(P, A, Q.Z["amp"], G, C, np.random.default_rng([6248, seed, int(100 * C), int(100 * G)]))
    t = Kp.table()
    out = [dict(seed=seed, G=G, C=C, version="registered", c=(o := D.split(t))["C"], g=o["gene"], r=o["organ"])]
    for tau, scale in itertools.product((0, .25, .5, 1), (False, True)):
        o = D.components(t, tau=tau, rescale=scale)
        out.append(dict(seed=seed, G=G, C=C, version=f"tau {tau}, scale {scale}", c=o["C"], g=o["G"], r=o["R"], se_gene=o["C_se_genes"], g_se_gene=o["G_se_genes"]))
    P.set()
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=24)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    Q.setup()
    with mp.get_context("fork").Pool(a.jobs) as pool:
        r = pd.DataFrame([x for y in pool.imap_unordered(go, [(1000 + s, c) for s in range(a.runs) for c in CASES]) for x in y])
    r.to_csv(HERE.parents[1] / "output/design.csv", index=False)
    pd.set_option("display.width", 200)
    print(r.groupby(["G", "C", "version"]).agg(c=("c", "mean"), sd=("c", "std"), se_gene=("se_gene", "mean"), g=("g", "mean"), g_sd=("g", "std"), g_se=("g_se_gene", "mean"), r=("r", "mean")).round(3).to_string())
