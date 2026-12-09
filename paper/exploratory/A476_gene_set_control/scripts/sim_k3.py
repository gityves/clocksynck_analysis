"""A476 addendum, K3 / K3r on the stage-S cohorts (regenerated from the same seeds by `sim.cohort`): the K1 moment
statistics in the clock plane and in 40 off-plane planes of the clock genes (`moments.off_plane`). The call's p and
Holm come from the clock rows of the stage-S draws; scoring is in `sim.py --stage score`.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A476_gene_set_control/scripts/sim_k3.py --reps 100 --jobs 6
Outputs: ../output/draws_k3/<scenario>_<n>.csv.gz
"""

from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd

import sim
from clocksync.moments import moment_contrast, off_plane

N_OFF, OFF_PERM = 40, 200


def replicate(scenario: str, seed: int, n: int) -> pd.DataFrame:
    t0 = time.time()
    t, donors = sim.cohort(scenario, seed, n)
    ws = {"clock": sim.WF, **{f"off_{i}": p for i, p in enumerate(off_plane(t, sim.WF, N_OFF,
                                                                               np.random.default_rng([seed, 41])))}}
    d = moment_contrast(t, ws, sim.ANCHORS, donors.status, sim.LEVELS, targets=sim.TARGETS, n_perm=OFF_PERM, seed=seed)
    d = d[d.compartment != "body"]
    print(f"K3 {scenario} n {n} seed {seed}: {time.time() - t0:.0f} s", flush=True)
    return d.assign(method="K3", scenario=scenario, n=n, seed=seed)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    sim.limit_threads(1)
    out = sim.OUT / "draws_k3"
    out.mkdir(parents=True, exist_ok=True)
    from joblib import Parallel, delayed
    for n in sim.SIZES:
        for scn in sim.SCENARIOS:
            f = out / f"{scn}_{n}.csv.gz"
            if f.exists():
                continue
            parts = Parallel(n_jobs=a.jobs)(delayed(replicate)(scn, s, n) for s in range(a.reps))
            pd.concat(parts, ignore_index=True).to_csv(f, index=False)
            print(f"== K3 {scn} n {n} done", flush=True)


if __name__ == "__main__":
    main()
