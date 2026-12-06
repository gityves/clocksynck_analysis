"""Audit, author's concern 10: the order tests (D_rho, arrangement) are applied when the reference group's pair-phase
spread reaches SPREAD_MIN_H = 1 h (A371). Is the observed spread an estimate of the true spread, or does noise alone
reach 1 h?

The spread is computed as compass does (`_order_vs_baseline` / `_arrangement`): the circular SD of the anchor-free pair
phases (`_phases`) of every compartment pair over the reference group's donors. Designs (three stromal anchors at
0 h; own noise psi 0.15; donors around the clock):
    one_phase   five organs at 0 h (true pair-phase spread 0: the order tests do not apply)
    gtexlike    five organs at -1.6 ... +1.6 h (true spread about 1 h, as GTEx's 1.32 h in A317)
for reference groups of 40, 80 and 150 donors and gene-level noise SD 0.05 or 0.35 (GTEx median). The true spread is
read on a 2,000-donor group without gene noise.

    python check_spread.py --reps 30 --jobs 4   ->  output/spread/{draws.csv, rates.csv}
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from common import OUT, WF, arms
from clocksync import pairwise as PW
from clocksync.config import limit_threads
from clocksync.waveform import HOURS

C = importlib.import_module("clocksync.compass")
ANCH = {"fibroblast": (1.0, 0.0, 0.15), "endothelial cell": (0.9, 0.0, 0.15), "pericyte": (0.8, 0.0, 0.15)}
DESIGNS = {"one_phase": {**ANCH, **{f"organ{i}": (0.8, 0.0, 0.15) for i in range(5)}},
           "gtexlike": {**ANCH, **{f"organ{i}": (0.8, 0.8 * (i - 2), 0.15) for i in range(5)}}}


def spread(t):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ph = C._phases(PW.states(t, WF), t, t.donor.unique()).dropna().to_numpy()
    return float(np.sqrt(-2 * np.log(abs(np.mean(np.exp(1j * ph / HOURS)))))) * HOURS


def one(design, n, tau, seed):
    limit_threads(1)
    t, _ = arms(DESIGNS[design], None, n=(n,), windows=((0, 24),), seed=seed, tau=tau, labels=("ref",),
                with_genome=False)
    return dict(design=design, n=n, tau=tau, seed=seed, spread_h=spread(t))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    truth = {}
    for g in DESIGNS:
        t, _ = arms(DESIGNS[g], None, n=(2000,), windows=((0, 24),), seed=999, tau=0.0, depth=1e9, labels=("ref",),
                    with_genome=False)
        truth[g] = spread(t)
    tasks = [(g, n, tau, r) for g in DESIGNS for n in (40, 80, 150) for tau in (0.05, 0.35) for r in range(a.reps)]
    d = pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(one)(*x) for x in tasks))
    d["true_spread_h"] = d.design.map(truth)
    out = OUT / "spread"
    out.mkdir(exist_ok=True)
    d.to_csv(out / "draws.csv", index=False)
    rates = d.groupby(["design", "n", "tau"]).agg(
        true_spread_h=("true_spread_h", "first"), median_spread_h=("spread_h", "median"),
        q05=("spread_h", lambda s: s.quantile(0.05)), q95=("spread_h", lambda s: s.quantile(0.95)),
        share_ge_1h=("spread_h", lambda s: float(np.mean(s >= C.SPREAD_MIN_H))), n_cohorts=("spread_h", "size"))
    rates.reset_index().to_csv(out / "rates.csv", index=False)
    print(rates.round(3).to_string())


if __name__ == "__main__":
    main()
