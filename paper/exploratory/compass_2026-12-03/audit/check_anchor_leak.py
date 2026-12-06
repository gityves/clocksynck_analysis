"""Audit check C2: does a change in ONE anchor leak into the per-compartment calls of compartments that did not change?

Per-compartment offsets and amplitude ratios of the comparison are read against the anchored host (arg and |z| of
the loading on the host, `Dataset.contrast`), not against the mean over compartments. Design: three stromal anchors and
five organs at -2 ... +2 h (the `test_compass._arms` layout), 60 + 60 donors around the clock, depth 2e6. In the
case arm only the fibroblast (the host's reference anchor) changes: scenario `shift3` 3 h later, `quiet05` amplitude
x 0.5; `null` nothing. Per cohort the contrast exactly as compass runs it (aligned permutations, arm prior, 300
permutations); BH over compartments x axes as compass's exploratory tier.

    python check_anchor_leak.py --reps 20 --jobs 4   ->  output/anchor_leak/{draws.csv, rates.csv}
    python check_anchor_leak.py --reps 20 --jobs 4 --scen shift3_pericyte quiet05_pericyte --out anchor_leak_nonref

With `--drop fibroblast` the same cohorts are re-read with the moved anchor out of the host (anchors: endothelial cell
and pericyte; the fibroblast becomes a target): the guard proposed in the report (improvement 1). The two remaining
anchors then have no host (their leave-one-out host would hold one anchor) and are not read.

    python check_anchor_leak.py --reps 20 --jobs 4 --drop fibroblast --out anchor_reread
"""

import argparse
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from common import ANCHORS, ORGANS5, OUT, arms
from scipy.stats import norm

from clocksync import stages as G
from clocksync import stats as S
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

SCEN = {"null": {}, "shift3": {"fibroblast": dict(shift_h=3.0)}, "quiet05": {"fibroblast": dict(amp=0.5)},
        # a non-reference anchor (the host's gauge is the anchor with most donors, ties: the first listed = fibroblast)
        "shift3_pericyte": {"pericyte": dict(shift_h=3.0)}, "quiet05_pericyte": {"pericyte": dict(amp=0.5)}}
CHANGED = {s: next(iter(c), None) for s, c in SCEN.items()}
COLS = dict(offset=("offset_diff_h", "p_offset"), volume=("log_z2_ratio", "p_log_z2"),
            coupling=("d_star", "p_star"), noise=("log_psi_ratio", "p_log_psi"))


def one(scen, seed, n_perm, drop=None):
    limit_threads(1)
    t, donors = arms(ORGANS5, {"case": SCEN[scen]}, seed=seed, with_genome=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c = Dataset(t, anchors=[a for a in ANCHORS if a != drop], donors=donors).contrast(
            "status", levels=("control", "case"), n_perm=n_perm, n_boot=0, seed=seed, host_prior="arm",
            permutation="aligned")
    tab = c.table
    rows = []
    for k in tab.index:
        if k not in c.null["offset_diff_h"]:  # no host: with --drop, the two remaining anchors (a LOO host needs 2)
            continue
        for a, (e, p) in COLS.items():
            est, nd = float(tab.loc[k, e]), c.null[e][k].to_numpy(float)
            if a == "offset":
                est, nd = float(S.wrap(est)), S.wrap(nd)
            z = est / np.nanstd(nd, ddof=1)
            pv = float(tab.loc[k, p])
            if pv <= 1.0 / (n_perm + 1) + 1e-12:  # compass `_adjusted`: a floored p becomes the normal tail of z
                pv = min(pv, float(2 * norm.sf(abs(z))))
            rows.append(dict(scenario=scen, seed=seed, compartment=k, axis=a, estimate=est, z=z,
                             p_raw=float(tab.loc[k, p]), p=pv))
    out = pd.DataFrame(rows)
    out["p_bh"] = G.bh(out.p.to_numpy())  # compass's exploratory tier: BH over compartments x axes
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--perm", type=int, default=300)
    ap.add_argument("--scen", nargs="*", default=["null", "shift3", "quiet05"])
    ap.add_argument("--out", default="anchor_leak")
    ap.add_argument("--drop", default=None, help="anchor left out of the host (read as a target)")
    a = ap.parse_args()
    res = Parallel(n_jobs=a.jobs)(delayed(one)(s, r, a.perm, a.drop) for s in a.scen for r in range(a.reps))
    d = pd.concat(res, ignore_index=True)
    out = OUT / a.out
    out.mkdir(exist_ok=True)
    d.to_csv(out / "draws.csv", index=False)
    changed = d.scenario.map(CHANGED).fillna("fibroblast")
    d["role"] = np.where(d.compartment == changed, "changed anchor",
                         np.where(d.compartment.isin(ANCHORS), "other anchors", "organs (unchanged)"))
    rates = d.groupby(["scenario", "role", "axis"]).agg(median_estimate=("estimate", "median"),
                                                         raw_p05=("p", lambda p: float(np.mean(p < 0.05))),
                                                         bh_p05=("p_bh", lambda p: float(np.mean(p < 0.05))),
                                                         n=("p", "size")).reset_index()
    rates.to_csv(out / "rates.csv", index=False)
    print(rates.to_string(index=False))


if __name__ == "__main__":
    main()
