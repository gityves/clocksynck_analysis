"""Audit, follow-up of `check_window.py` (10 cohorts per scenario): the false-call rate of the joint offset distance Q
(compass `_body_stats`, "offsets (joint)") under unequal host spread, with more cohorts.

Same design and seeds as `check_window.py` (three stromal anchors, seven organs, 60 + 60 donors), scenarios `same`
(both arms 08-18 h), `narrow` (case 11-15 h), `day_night` (control around the clock) and `quiet07` (every
compartment's amplitude x 0.7; no reorganization). Clock statistic only, no gene sets: in `check_window.py` they
removed none of the 6 Q calls that passed Holm (all above both families' q95). Per cohort: Q, its permutation p and z,
its Holm-adjusted p over the four body-wide statistics (compass `_body_holm`), "called" as compass calls it without
gene sets (p_holm < 0.05 and z > 0), the median log V ratio, and the share of compartments whose offset |z| (estimate /
permutation SD) exceeds 1.96. Seeds 0-9 reproduce `check_window.py`'s cohorts (clock genes identical).

    RUN_CAP_GB=12 paper/common/run.sh check_q_window.py --reps 30 --jobs 3   ->  output/q_window/{draws.csv, rates.csv}
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from check_window import BASE, LEVELS, SCEN, ST
from common import ANCHORS, OUT, WF, arms
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")


def one(scen, seed):
    limit_threads(1)
    windows, change = SCEN[scen]
    t, d = arms(BASE, {"case": change}, n=(60, 60), windows=windows, seed=seed, with_genome=False)
    lab = d.status
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = Dataset(t, anchors=list(ANCHORS), donors=d, waveform=WF)
        c = C._contrast(ds, lab, LEVELS, ds.compartments, [], ST["perm"], 0, seed)
        if c.table.get("status", pd.Series(dtype=str)).astype(str).str.startswith("not estimable").all():
            return dict(scenario=scen, seed=seed, Q=np.nan, p=np.nan, called=False)
        ks = [k for k in ds.compartments if str(c.table.status.get(k, "")) == "ok"]
        b = C._body_stats(c, ks)
        q = b["offsets (joint)"]
        p_holm = float(C.G.holm(np.array([b[k]["p"] for k in C.BODY_STATS], float))[-1])
        zs = np.array([C._z(c, "offset_diff_h", k, "offset") for k in ks], float)
    return dict(scenario=scen, seed=seed, Q=q["estimate"], p=q["p"], z=q["z"], p_holm=p_holm,
                called=bool(p_holm < C.ALPHA and q["p"] < C.ALPHA and q["z"] > 0),
                log_V_ratio=float(np.nanmedian(c.table.log_V_ratio.astype(float))),
                share_offset_z196=float(np.nanmean(np.abs(zs) > 1.96)), n_compartments=len(ks))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    d = pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(one)(s, r) for s in SCEN for r in range(a.reps)))
    out = OUT / "q_window"
    out.mkdir(exist_ok=True)
    d.to_csv(out / "draws.csv", index=False)
    r = d.groupby("scenario").agg(n=("Q", "size"), median_Q=("Q", "median"),
                                  p_below_005=("p", lambda s: float((s < 0.05).mean())), called=("called", "mean"),
                                  median_log_V_ratio=("log_V_ratio", "median"),
                                  share_offset_z196=("share_offset_z196", "mean"))
    v = np.exp(r.median_log_V_ratio)
    r["predicted_inflation"] = (1 + 1 / v) * (1 + v) / 4
    r["observed_inflation"] = r.median_Q / r.loc["same", "median_Q"]
    r.to_csv(out / "rates.csv")
    print(r.round(3).to_string())


if __name__ == "__main__":
    main()
