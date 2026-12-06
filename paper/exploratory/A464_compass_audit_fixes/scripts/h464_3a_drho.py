"""A464 H464.3 (a): calibration of the disattenuated D_rho (compass `_order_vs_baseline`: each arm's rho divided by
sqrt(reliability_arm x reliability_baseline), split-half reliabilities), synthetic data only.

Design as the audit's `check_drho.py` (same builders, same seeds = cohort index): baseline 80 donors, control 60,
case 60, sampled around the clock; three stromal anchors, five organs ("wide": -2 ... +2 h, psi 0.08; "gtexlike":
-1.6 ... +1.6 h, psi 0.15). Gene noise 0.05 or 0.35. Scenarios on the case arm: null; quiet07 (clock amplitude x 0.7);
noisy3 (own noise psi x 3); reorder (organs shifted -3, +3, -3, +3, -3 h). Clock statistic only (gene_set_perm 0).
Per cohort: estimate (disattenuated D_rho), p, rho per arm, baseline reliability and its 5 % bound.
Pass (H464.3 a): null <= 0.10, quiet07 <= 0.10, noisy3 <= 0.10 in every design x noise cell; reorder >= 0.80.

    python h464_3a_drho.py --reps 30 --jobs 6 --perm 200 [--smoke]  ->  output/h464_3/a/{draws.csv, rates.csv, summary.txt}
"""

import argparse
import importlib
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parents[1] / "compass_2026-12-03" / "audit"
sys.path[:0] = [str(AUDIT)]
from common import ORGANS5, WF, arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

C = importlib.import_module("clocksync.compass")
SCEN = {"null": {}, "quiet07": {k: dict(amp=0.7) for k in ORGANS5}, "noisy3": {k: dict(psi=3.0) for k in ORGANS5},
        "reorder": {f"organ{i}": dict(shift_h=s) for i, s in enumerate((-3, 3, -3, 3, -3))}}
LEVELS, BASE = ("control", "case"), "baseline"
DESIGNS = {"wide": ORGANS5,
           "gtexlike": {**{k: (a, ph, 0.15) for k, (a, ph, _) in ORGANS5.items() if not k.startswith("organ")},
                        **{f"organ{i}": (0.8, 0.8 * (i - 2), 0.15) for i in range(5)}}}
OUT = HERE.parent / "output" / "h464_3" / "a"
RAW = AUDIT / "output" / "drho" / "rates.csv"


def one(design, scen, tau, seed, n_perm):
    limit_threads(1)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, d = arms(DESIGNS[design], {"case": SCEN[scen]}, n=(80, 60, 60), windows=((0, 24),) * 3, seed=seed, tau=tau,
                    labels=(BASE,) + LEVELS, with_genome=False)
        o = C._order_vs_baseline(t, WF, {}, d.status, LEVELS, BASE, dict(rho_perm=n_perm, gene_set_perm=0), seed, False)
    return dict(design=design, scenario=scen, tau=tau, seed=seed, estimate=o["estimate"], p=o["p"],
                rho_first=o["rho_first"], rho_second=o["rho_second"], baseline_reliability=o["baseline_reliability"],
                baseline_reliability_lo=o["baseline_reliability_lo"], seconds=time.time() - t0)


def rates_of(d):
    r = d.groupby(["design", "tau", "scenario"]).agg(
        n=("p", "size"), called_p05=("p", lambda p: float(np.mean(p < 0.05))), median_estimate=("estimate", "median"),
        median_rho_first=("rho_first", "median"), median_rho_second=("rho_second", "median"),
        median_rel=("baseline_reliability", "median"), median_rel_lo=("baseline_reliability_lo", "median"),
        median_seconds=("seconds", "median")).reset_index()
    if RAW.exists():
        raw = pd.read_csv(RAW).rename(columns={"called_p05": "raw_called_p05"})
        r = r.merge(raw[["design", "tau", "scenario", "raw_called_p05"]], on=["design", "tau", "scenario"], how="left")
    return r


def summary(r, smoke):
    lines = ["H464.3 (a): disattenuated D_rho calibration" + ("  [SMOKE: not results]" if smoke else ""), ""]
    ok = True
    for (g, tau), x in r.groupby(["design", "tau"]):
        s = x.set_index("scenario").called_p05
        passed = {"null": s["null"] <= 0.10, "quiet07": s["quiet07"] <= 0.10, "noisy3": s["noisy3"] <= 0.10,
                  "reorder": s["reorder"] >= 0.80}
        ok &= all(passed.values())
        lines.append(f"{g:9s} tau {tau:4.2f}: " + ", ".join(f"{k} {s[k]:.3f} ({'ok' if v else 'FAIL'})"
                                                          for k, v in passed.items()))
    lines += ["", f"H464.3 (a) {'PASSES' if ok else 'FAILS'} (null/quiet07/noisy3 <= 0.10 and reorder >= 0.80 in every cell)"
              f"; cohorts per cell: {int(r.n.min())}-{int(r.n.max())}"]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--perm", type=int, default=200)
    ap.add_argument("--smoke", action="store_true", help="1 cohort per cell, 20 permutations, output to out/smoke")
    a = ap.parse_args()
    if a.smoke:
        a.reps, a.perm = 1, 20
    out = OUT / "smoke" if a.smoke else OUT
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(g, s, tau, r) for g in DESIGNS for tau in (0.05, 0.35) for s in SCEN for r in range(a.reps)]
    rows, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(one)(*x, a.perm) for x in tasks)
    for k, row in enumerate(gen, 1):
        rows.append(row)
        print(f"[{k}/{len(tasks)}] {row['design']} tau {row['tau']} {row['scenario']} seed {row['seed']} "
              f"p {row['p']:.3f} est {row['estimate']:.3f} ({row['seconds']:.0f} s, {time.time() - t0:.0f} s elapsed)",
              flush=True)
        if k % 20 == 0:
            pd.DataFrame(rows).to_csv(out / "draws.csv", index=False)
    d = pd.DataFrame(rows).sort_values(["design", "tau", "scenario", "seed"])
    d.to_csv(out / "draws.csv", index=False)
    r = rates_of(d)
    r.to_csv(out / "rates.csv", index=False)
    s = summary(r, a.smoke)
    (out / "summary.txt").write_text(s + "\n")
    print(r.round(3).to_string(index=False))
    print(s)


if __name__ == "__main__":
    main()
