"""Audit check C5b: does the between-arm arrangement test (compass `_arrangement`: circular correlation of the two arms'
anchor-free pair phases against label permutations) also call a loss of precision "reordered", as D_rho does
(`check_drho.py`)?

Same cohorts as `check_drho.py` (same seeds, designs, scenarios and gene-level noise), the baseline group left out:
control (60 donors, the reference arm) vs case (60), around the clock. Clock statistic only, 200 relabellings (paper
mode's rho_perm), no gene sets (they carry no order; with them calls would be fewer). Per cohort: rho between the
arms, its permutation p, the reference spread and the verdict.

    python check_arrangement.py --reps 25 --jobs 1 --designs gtexlike   ->  output/arrangement/{draws.csv, rates.csv}
"""

import argparse
import importlib
import warnings

import pandas as pd
from joblib import Parallel, delayed

from check_drho import BASE, DESIGNS, LEVELS, SCEN
from common import OUT, WF, arms
from clocksync.config import limit_threads

C = importlib.import_module("clocksync.compass")


def one(design, scen, tau, seed, n_perm):
    limit_threads(1)
    t, d = arms(DESIGNS[design], {"case": SCEN[scen]}, n=(80, 60, 60), windows=((0, 24),) * 3, seed=seed, tau=tau,
                labels=(BASE,) + LEVELS, with_genome=False)
    lab = d.status[d.status.isin(LEVELS)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        o = C._arrangement(t, WF, {}, False, lab, LEVELS, dict(rho_perm=n_perm, gene_set_perm=0), seed)
    return dict(design=design, scenario=scen, tau=tau, seed=seed, rho=o.get("rho"), p=o.get("p"), z=o.get("z"),
                ref_spread_h=o.get("ref_spread_h"), verdict=str(o.get("verdict", "")).split(" (")[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--perm", type=int, default=200)
    ap.add_argument("--designs", nargs="+", default=list(DESIGNS))
    a = ap.parse_args()
    tasks = [(g, s, tau, r) for g in a.designs for tau in (0.05, 0.35) for s in SCEN for r in range(a.reps)]
    d = pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(one)(*x, a.perm) for x in tasks))
    out = OUT / "arrangement"
    out.mkdir(exist_ok=True)
    d.to_csv(out / "draws.csv", index=False)
    rates = d.groupby(["design", "tau", "scenario"]).agg(
        n=("p", "size"), called_p05=("p", lambda s: float((s < 0.05).mean())), median_rho=("rho", "median"),
        median_spread_h=("ref_spread_h", "median"),
        not_applicable=("verdict", lambda s: float(s.str.startswith("not applicable").mean())))
    rates.reset_index().to_csv(out / "rates.csv", index=False)
    print(rates.round(3).to_string())


if __name__ == "__main__":
    main()
