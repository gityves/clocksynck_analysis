"""A464 H464.4 fallback: thresholds of the per-arm noise flag (compass `ARM_NOISE_FLAG`), from the distributions of the
flag's two quantities in the H464.4 cells (the fallback registered "thresholds from the 0.20 / 0.35 and depth cells'
distributions, reported").

Same cohorts as `h464_4_arm_weights.py` (same seeds). Per cohort, compass `_arm_noise` quantities: gene-level noise
share of psi per arm (`Dataset.gene_noise().plane_noise / psi`, median over compartments) and median depth per arm;
written as |share difference| and depth ratio. Reported: quantiles per cell and the share of cohorts each candidate
threshold flags.

    python h464_4_flag.py --reps 30 --jobs 8   ->  output/h464_4/flag_quantities.csv, flag_summary.txt
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from h464_4_arm_weights import LEVELS, OUT, SCEN, cohort
from clocksync.config import limit_threads
from clocksync.dataset import Dataset
from common import ANCHORS

C = importlib.import_module("clocksync.compass")


def one(scen, seed):
    limit_threads(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, d = cohort(scen, seed)
        ds = Dataset(t, anchors=list(ANCHORS), donors=d)
        lab = d.status
        res = type("R", (), {"settings": {}})()
        C._arm_noise(ds, lab, LEVELS, [], res)
    a, b = (res.settings["arm_noise"][g] for g in LEVELS)
    dep = sorted([a["median_depth"], b["median_depth"]])
    return dict(scenario=scen, seed=seed, share_control=a["gene_noise_share"], share_case=b["gene_noise_share"],
                d_share=abs(a["gene_noise_share"] - b["gene_noise_share"]), depth_ratio=dep[1] / max(dep[0], 1.0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    rows = Parallel(n_jobs=a.jobs)(delayed(one)(s, r) for s in SCEN for r in range(a.reps))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "flag_quantities.csv", index=False)
    q = d.groupby("scenario")[["share_control", "share_case", "d_share", "depth_ratio"]].quantile(
        [0.05, 0.5, 0.95]).unstack()
    out = ["H464.4 fallback: per-arm noise flag quantities (quantiles 5 / 50 / 95 % per cell)", q.round(3).to_string(),
           ""]
    for th in (0.05, 0.10, 0.15, 0.20):
        out.append(f"share threshold {th:.2f}: flagged " + ", ".join(
            f"{s} {np.mean(g.d_share > th):.2f}" for s, g in d.groupby("scenario")))
    for th in (1.5, 2.0, 3.0):
        out.append(f"depth-ratio threshold {th:g}: flagged " + ", ".join(
            f"{s} {np.mean(g.depth_ratio > th):.2f}" for s, g in d.groupby("scenario")))
    txt = "\n".join(out)
    (OUT / "flag_summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
