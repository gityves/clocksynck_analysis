"""A464 H464.3 (b): the reliability level from which the order tests apply, synthetic data only.

Design: the audit's "gtexlike" design (three stromal anchors at 0 h, psi 0.15, five organs at 0.8 (i - 2) x SCALE h),
gene noise 0.35, donors around the clock. Baseline (reference) groups of 40, 80 and 150 donors; arms 60 + 60; spread
scale 0 (one shared phase), 0.1, 0.25, 0.5, 0.75, 1.0, 1.5. The case arm is the reorder scenario of `check_drho.py`
(organs shifted -3, +3, -3, +3, -3 h). Per cohort: the baseline's split-half reliability bound
(`baseline_reliability_lo`, 5 % quantile over 200 halvings) and whether the disattenuated D_rho has p < 0.05.
Logistic fit of called (0/1) on the bound over all cohorts; rel* = the bound at which the fitted power is 0.8 (NaN if
not within [0, 0.95]). Pass (H464.3 b): rel* exists and, at scale 0, the share of cohorts with bound >= rel* is <= 0.05
at every n.

    python h464_3b_threshold.py --reps 30 --jobs 6 --perm 100 [--smoke]  ->  output/h464_3/b/{draws.csv, rates.csv, summary.txt}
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
sys.path[:0] = [str(HERE.parents[1] / "compass_2026-12-03" / "audit")]
from common import ANCHORS, WF, arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

C = importlib.import_module("clocksync.compass")
LEVELS, BASE = ("control", "case"), "baseline"
SCALES = (0.0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5)
NS = (40, 80, 150)
TAU = 0.35
REORDER = {"case": {f"organ{i}": dict(shift_h=s) for i, s in enumerate((-3, 3, -3, 3, -3))}}
OUT = HERE.parent / "output" / "h464_3" / "b"


def design(scale):
    return {**{k: (a, 0.0, 0.15) for k, a in zip(ANCHORS, (1.0, 0.9, 0.8))},
            **{f"organ{i}": (0.8, 0.8 * (i - 2) * scale, 0.15) for i in range(5)}}


def one(n, scale, seed, n_perm):
    limit_threads(1)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, d = arms(design(scale), REORDER, n=(n, 60, 60), windows=((0, 24),) * 3, seed=seed, tau=TAU,
                    labels=(BASE,) + LEVELS, with_genome=False)
        o = C._order_vs_baseline(t, WF, {}, d.status, LEVELS, BASE, dict(rho_perm=n_perm, gene_set_perm=0), seed, False)
    return dict(n=n, scale=scale, seed=seed, bound=o["baseline_reliability_lo"], reliability=o["baseline_reliability"],
                spread_h=o["baseline_spread_h"], estimate=o["estimate"], p=o["p"], called=float(o["p"] < 0.05),
                seconds=time.time() - t0)


def logit_fit(x, y, iters=100):
    """Newton fit of logit P(y = 1) = b0 + b1 x with a tiny ridge (stable under separation); returns (b0, b1)."""
    X = np.column_stack([np.ones_like(x), x])
    b = np.zeros(2)
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        g = X.T @ (y - p) - 1e-4 * b
        H = X.T @ (X * (p * (1 - p))[:, None]) + 1e-4 * np.eye(2)
        step = np.linalg.solve(H, g)
        step = np.clip(step, -5, 5)
        b += step
        if np.max(np.abs(step)) < 1e-9:
            break
    return b


def rel_star(d):
    ok = d.dropna(subset=["bound", "called"])
    if len(ok) < 10 or ok.called.nunique() < 2:
        return np.nan, np.nan, np.nan
    b0, b1 = logit_fit(ok.bound.to_numpy(float), ok.called.to_numpy(float))
    star = (np.log(0.8 / 0.2) - b0) / b1 if b1 > 0 else np.nan
    return (float(star) if 0 <= star <= 0.95 else np.nan), float(b0), float(b1)


def summary(d, star, b0, b1, smoke):
    z = d[d.scale == 0]
    lines = ["H464.3 (b): reliability threshold" + ("  [SMOKE: not results]" if smoke else ""), "",
             f"logistic fit of called on the bound: intercept {b0:.3f}, slope {b1:.3f}; rel* = {star:.3f}"
             f" (NaN: power 0.8 not reached within [0, 0.95]); cohorts {len(d)}"]
    ok = bool(np.isfinite(star))
    for n, x in z.groupby("n"):
        sh = float(np.mean(x.bound >= star)) if np.isfinite(star) else np.nan
        ok &= bool(sh <= 0.05)
        lines.append(f"scale 0, n {n}: share bound >= rel* = {sh:.3f} ({'ok' if sh <= 0.05 else 'FAIL'}); median bound "
                     f"{x.bound.median():.2f}; called {x.called.mean():.3f}")
    lines += ["", f"H464.3 (b) {'PASSES' if ok else 'FAILS'} (rel* exists and one-phase share <= 0.05 at every n)"]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--perm", type=int, default=100)
    ap.add_argument("--smoke", action="store_true", help="1 cohort per cell, 20 permutations, output to out/smoke")
    a = ap.parse_args()
    if a.smoke:
        a.reps, a.perm = 1, 20
    out = OUT / "smoke" if a.smoke else OUT
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(n, s, r) for n in NS for s in SCALES for r in range(a.reps)]
    rows, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(one)(*x, a.perm) for x in tasks)
    for k, row in enumerate(gen, 1):
        rows.append(row)
        print(f"[{k}/{len(tasks)}] n {row['n']} scale {row['scale']} seed {row['seed']} bound {row['bound']:.2f} "
              f"called {int(row['called'])} ({row['seconds']:.0f} s, {time.time() - t0:.0f} s elapsed)", flush=True)
        if k % 20 == 0:
            pd.DataFrame(rows).to_csv(out / "draws.csv", index=False)
    d = pd.DataFrame(rows).sort_values(["n", "scale", "seed"])
    d.to_csv(out / "draws.csv", index=False)
    star, b0, b1 = rel_star(d)
    r = d.groupby(["n", "scale"]).agg(cohorts=("called", "size"), power=("called", "mean"), median_bound=("bound", "median"),
                                      median_reliability=("reliability", "median"), median_spread_h=("spread_h", "median"),
                                      median_seconds=("seconds", "median")).reset_index()
    r["rel_star"] = star
    r["share_bound_ge_rel_star"] = [float(np.mean(d[(d.n == n) & (d.scale == s)].bound >= star)) if np.isfinite(star)
                                    else np.nan for n, s in zip(r.n, r.scale)]
    r.to_csv(out / "rates.csv", index=False)
    s = summary(d, star, b0, b1, a.smoke)
    (out / "summary.txt").write_text(s + "\n")
    print(r.round(3).to_string(index=False))
    print(s)


if __name__ == "__main__":
    main()
