"""A580 follow-up (calibration on healthy GTEx tissue only): does removing the main axes of expression that hold neither clock nor output
genes sharpen the reading of outputs against their clock? Sudden deaths, 0 / 5 / 10 / 20 axes, shared programme.

    python precision.py       # ../output/precision.csv
"""
import sys
from multiprocessing import Pool
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np
import pandas as pd
import a580
from clocksync.config import limit_threads
from common import clock_outputs as C

AXES, REPS = (0, 5, 10, 20), 20


def task(t):
    limit_threads(1)
    X, i, rows = T[t], sorted(T).index(t), []
    X = X[0]
    w0 = C.shared_programme()
    for k in AXES:
        Y = X.without_axes(k, exclude=w0.genes)
        w = C.restrict(w0, Y.level.index)
        S = C.scores(Y, C.CLOCK, [w, *C.matched_programmes(Y, w, 200, [580, i])], np.zeros(len(Y.y), int))
        b = C.baseline(S, rng=[580, i, 1])
        lite = C.scores(Y, C.CLOCK, [w], np.zeros(len(Y.y), int))
        rng, sd = np.random.default_rng([580, i, 2]), []
        for _ in range(REPS):
            case = rng.permuted(np.arange(len(Y.y)) % 2 == 0)
            r = C.contrast(lite, case, n_perm=199, n_boot=2, rng=rng)
            sd.append((np.std(r["null_a"].real), np.std(r["null_a"].imag)))
        n, sd = len(Y.y), np.median(sd, 0) * np.sqrt(len(Y.y) / 200)              # scaled to 100 persons per arm
        g = C.reading(S, np.ones(n, bool))
        rows.append(dict(tissue=t, axes=k, donors=n, align=b["align"], companion_q95=b["companion_q95"], p_companion=b["p_companion"], rel=g["clock_rel"], gain=g["gain"],
                         offset_h=g["shift_h"], mde_gain=2.8 * sd[0], mde_h=2.8 * sd[1] * 12 / np.pi))
    return rows


if __name__ == "__main__":
    limit_threads(8)
    T = a580.gtex_tissues(60, (1, 2), False)
    with Pool(8) as pool:
        R = pd.DataFrame([r for x in pool.map(task, sorted(T), chunksize=1) for r in x])
    R.to_csv(a580.OUT / "precision.csv", index=False)
    pd.set_option("display.width", 200)
    R["follows"] = R.p_companion <= 0.05
    print(R.groupby("axes").agg(tissues=("tissue", "size"), follows=("follows", "mean"), align=("align", "median"), q95=("companion_q95", "median"), rel=("rel", "median"),
                                gain=("gain", "median"), offset=("offset_h", "median"), mde_gain=("mde_gain", "median"), mde_h=("mde_h", "median")).round(3).to_string())
    print(R.pivot(index="tissue", columns="axes", values="mde_gain").round(2).to_string())
