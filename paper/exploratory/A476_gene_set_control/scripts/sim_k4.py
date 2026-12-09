"""A476 second addendum, K4 on the stage-S cohorts (regenerated from the same seeds by `sim.cohort`, depth05 included):
moment contrasts net of counting noise (`moment_contrast(style="fit")`) for the clock, the 40 off-plane planes of K3
(same planes: rng [seed, 41]) and the 20 responsive sets of stage S (same draw: rng [seed, 31, 1]). The call's p and
Holm come from the clock rows of the stage-S draws; scoring is in `sim.py --stage score`. Timing per replicate is logged
(descriptive speed outcome).

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A476_gene_set_control/scripts/sim_k4.py --reps 100 --jobs 6
    ... sim_k4.py --style fit2 --name K5      # later design iterations: another moment style, its own draws
Outputs: ../output/draws_<name lower>/<scenario>_<n>.csv.gz (with a `seconds` column per replicate)
"""

from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd

import sim
from clocksync.moments import moment_contrast, off_plane
from clocksync.pairwise import companions

N_OFF, PERM = 40, 200


def replicate(scenario: str, seed: int, n: int, style: str = "fit", name: str = "K4") -> pd.DataFrame:
    t, donors = sim.cohort(scenario, seed, n)
    t0 = time.time()
    ws = {"clock": sim.WF,
          **{f"off_{i}": p for i, p in enumerate(off_plane(t, sim.WF, N_OFF, np.random.default_rng([seed, 41])))},
          **{f"responsive_{i}": w for i, w in enumerate(companions(t, sim.N_SETS, "responsive",
                                                                     np.random.default_rng([seed, 31, 1]), sim.WF))}}
    d = moment_contrast(t, ws, sim.ANCHORS, donors.status, sim.LEVELS, targets=sim.TARGETS, n_perm=PERM, seed=seed,
                        style=style)
    sec = time.time() - t0
    d = d[d.compartment != "body"]
    print(f"{name} {scenario} n {n} seed {seed}: {sec:.1f} s", flush=True)
    return d.assign(method=name, scenario=scenario, n=n, seed=seed, seconds=sec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--style", default="fit")
    ap.add_argument("--name", default="K4")
    a = ap.parse_args()
    sim.limit_threads(1)
    out = sim.OUT / f"draws_{a.name.lower()}"
    out.mkdir(parents=True, exist_ok=True)
    from joblib import Parallel, delayed
    for n in sim.SIZES:
        for scn in sim.SCENARIOS:
            f = out / f"{scn}_{n}.csv.gz"
            if f.exists():
                continue
            parts = Parallel(n_jobs=a.jobs)(delayed(replicate)(scn, s, n, a.style, a.name) for s in range(a.reps))
            pd.concat(parts, ignore_index=True).to_csv(f, index=False)
            print(f"== {a.name} {scn} n {n} done", flush=True)


if __name__ == "__main__":
    main()
