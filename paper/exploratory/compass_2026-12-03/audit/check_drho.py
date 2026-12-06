"""Audit check C5: calibration and confounds of D_rho (organ order against a baseline group, compass `_order_vs_baseline`,
A317 form), never simulated before (author's concern 2).

Design: three groups sampled around the clock, baseline 80 donors, control 60, case 60; three stromal anchors and five
organs at -2 ... +2 h (spread > 1 h, so D_rho applies). Scenarios on the case arm:
    null      nothing differs
    quiet07   every compartment's clock amplitude x 0.7 (same order)
    noisy3    every compartment's own noise psi x 3 (same order)
    reorder   organs shifted by -3, +3, -3, +3, -3 h (a true change of order; the compass unit test's)
Gene-level noise SD 0.05 (simulate's default) or 0.35 (GTEx median, A463b). The clock statistic only (no gene sets:
the sets carry no clock order, so they cannot remove a call made by a loss of precision; calls with the sets would be
fewer). Per cohort: compass's D_rho, its permutation p (200 relabellings), rho per arm, and each arm's mean |pair r|
(the pair coherence that A317 H317.2 reads as C) on the same anchor-free states.

    python check_drho.py --reps 30 --jobs 4   ->  output/drho/{draws.csv, rates.csv}
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from common import ORGANS5, OUT, WF, arms
from clocksync import pairwise as PW
from clocksync.config import limit_threads

C = importlib.import_module("clocksync.compass")
SCEN = {"null": {}, "quiet07": {k: dict(amp=0.7) for k in ORGANS5}, "noisy3": {k: dict(psi=3.0) for k in ORGANS5},
        "reorder": {f"organ{i}": dict(shift_h=s) for i, s in enumerate((-3, 3, -3, 3, -3))}}
LEVELS, BASE = ("control", "case"), "baseline"
# "wide": organs at -2 ... +2 h, psi 0.08 (the unit test's); "gtexlike": organs at -1.6 ... +1.6 h and psi 0.15, so that
# the baseline pair-phase spread (about 1.3 h) and rho sit nearer GTEx's (A317: spread 1.32 h, rho 0.74 post-mortem)
DESIGNS = {"wide": ORGANS5,
           "gtexlike": {**{k: (a, ph, 0.15) for k, (a, ph, _) in ORGANS5.items() if not k.startswith("organ")},
                        **{f"organ{i}": (0.8, 0.8 * (i - 2), 0.15) for i in range(5)}}}


def coherence(t, donors):
    z = PW.states(t, WF)
    sub = np.flatnonzero(t.donor.isin(donors).to_numpy())
    r = [PW.pair_r(z[sub], p) for p in PW.pair_index(t.iloc[sub])]
    return float(np.nanmean(np.abs(r)))


def one(design, scen, tau, seed, n_perm):
    limit_threads(1)
    t, d = arms(DESIGNS[design], {"case": SCEN[scen]}, n=(80, 60, 60), windows=((0, 24),) * 3, seed=seed, tau=tau,
                labels=(BASE,) + LEVELS, with_genome=False)
    lab = d.status
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        o = C._order_vs_baseline(t, WF, {}, lab, LEVELS, BASE, dict(rho_perm=n_perm, gene_set_perm=0), seed, False)
    coh = {g: coherence(t, lab.index[lab == g]) for g in (BASE,) + LEVELS}
    return dict(design=design, scenario=scen, tau=tau, seed=seed, D_rho=o["estimate"], p=o["p"], z=o["z"], rho_control=o["rho_first"],
                rho_case=o["rho_second"], spread_h=o["baseline_spread_h"], n_pairs=o["n_pairs"],
                coh_baseline=coh[BASE], coh_control=coh["control"], coh_case=coh["case"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--perm", type=int, default=200)
    a = ap.parse_args()
    tasks = [(g, s, tau, r) for g in DESIGNS for tau in (0.05, 0.35) for s in SCEN for r in range(a.reps)]
    res = Parallel(n_jobs=a.jobs)(delayed(one)(g, s, tau, r, a.perm) for g, s, tau, r in tasks)
    d = pd.DataFrame(res)
    out = OUT / "drho"
    out.mkdir(exist_ok=True)
    d.to_csv(out / "draws.csv", index=False)
    rates = d.groupby(["design", "tau", "scenario"]).agg(
        n=("p", "size"), called_p05=("p", lambda p: float(np.mean(p < 0.05))), median_D_rho=("D_rho", "median"),
        median_rho_control=("rho_control", "median"), median_rho_case=("rho_case", "median"),
        median_coh_control=("coh_control", "median"), median_coh_case=("coh_case", "median"),
        median_spread_h=("spread_h", "median")).reset_index()
    rates.to_csv(out / "rates.csv", index=False)
    print(rates.to_string(index=False))


if __name__ == "__main__":
    main()
