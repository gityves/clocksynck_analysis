"""A569 Part A: error rates and power of the rival test, with LR' on the same data. output/sim_a.csv, sim_a_rates.csv
    python simulate_a.py [--reps 150] [--jobs 12]"""
import argparse
import itertools
import time
import warnings

import numpy as np
import pandas as pd
import rival as R
from clocksync._core.pattern import likelihood_test
from clocksync.config import limit_threads
from joblib import Parallel, delayed

WINDOW = {"clock, whole day": (0, 24), "clock, 8-18 h": (8, 18), "clock, 18-22 h": (18, 22)}
KINDS = (*WINDOW, "morning arm", "night arm", "arms independent")


def one(kind, n, strength, perturbed, seed):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([569, KINDS.index(kind), n, int(10 * strength), perturbed, seed])
    amp = R.AMP * (np.exp(rng.normal(0, 0.3, 14)) if perturbed else 1)
    psi = R.PSI + (rng.normal(0, 1.5, 14) * 2 * np.pi / 24 if perturbed else 0)
    if kind in WINDOW:
        phase = (rng.uniform(*WINDOW[kind], n) + rng.normal(0, 1, n)) * 2 * np.pi / 24
        signal = strength * np.exp(rng.normal(0, 0.3, n))[:, None] * amp * np.cos(phase[:, None] - psi)
    else:
        arms = {"morning arm": (1, 0), "night arm": (0, 1), "arms independent": (1, 1)}[kind]
        signal = strength / np.sqrt(2) * amp * sum(a * rng.standard_normal((n, 1)) * m for a, m in zip(arms, (R.MORNING, ~R.MORNING)))
    offset, depth = rng.normal(0, 0.15, (n, 1)), 3e6
    counts = rng.poisson(depth * np.exp(rng.uniform(np.log(2e-5), np.log(3e-4), 14) + offset + signal + rng.normal(0, 0.25, (n, 14))))
    t = pd.DataFrame(counts, columns=R.GENES).assign(donor=[f"d{i}" for i in range(n)], compartment="k", depth=depth, stratum="s")
    y = np.log(np.maximum(counts, 0.5) / depth) - offset - rng.normal(0, 0.05, (n, 1))
    return dict(kind=kind, n=n, strength=strength, perturbed=perturbed, seed=seed, p_LR=likelihood_test(t, R.A.WF, 200, rng)["p"],
                **R.rival_test(y - y.mean(0), rng=rng))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=150)
    ap.add_argument("--jobs", type=int, default=12)
    a = ap.parse_args()
    t0, rows = time.time(), []
    for cell in itertools.product(KINDS, (30, 65), (0.5, 1.0), (False, True)):
        rows += Parallel(a.jobs)(delayed(one)(*cell, s) for s in range(a.reps))
        d = pd.DataFrame(rows[-a.reps:])
        print(f"{time.time() - t0:6.0f} s", cell, f"LR' {(d.p_LR < .05).mean():.2f}", d.call.value_counts(normalize=True).round(2).to_dict(), flush=True)
    d = pd.DataFrame(rows)
    name = "sim_a" if a.reps >= 150 else "check_a"
    d.to_csv(R.OUT / f"{name}.csv", index=False)
    key = ["kind", "n", "strength", "perturbed"]
    r = d.groupby(key).call.value_counts(normalize=True).unstack(fill_value=0).join(d.groupby(key).p_LR.apply(lambda p: (p < 0.05).mean()).rename("LR_called"))
    r.to_csv(R.OUT / f"{name}_rates.csv")
    print(r.round(3).to_string())
