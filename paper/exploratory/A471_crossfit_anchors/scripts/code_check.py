"""A471 stage 0, code check of `clocksync.anchors.crossfit` on simulated cohorts (registered before any real data).

Design (registry): n 80 donors over the whole day, eight compartments: four coupled to one host (coupling 0.8:
|z| 1, psi 0.125, host spread V 1), two with a clock of their own at a random phase to the host (detached, same psi),
two sharing a strong non-clock signal (no clock). `clocksync.simulate` holds the clock genes only, so the non-clock
signal is a random gene loading on those genes (`shared_load`), carried by the two non-clock compartments only
(simulated with the same donor times, a second call). 20 seeds, crossfit with 10 splits (20 folds) each.
Pass: each coupled compartment selected in >= 90 % of folds and no detached or non-clock compartment in > 10 %
(over the 20 seeds x 20 folds).
Descriptive addition (post hoc, decides nothing): the same with the non-clock signal carried by every compartment.
`--edges pairing`: edges from the pairing test only (the rule as first registered); `--edges shape` (stage-0 note):
pairing and clock shape (acrophase null per pair).

    python code_check.py [--seeds 20] [--jobs 16] [--edges shape|pairing]
Outputs: output/code_check_folds_<edges>.csv (seed, variant, compartment, frequency), output/code_check_<edges>.csv.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

OUT = Path(__file__).resolve().parents[1] / "output"
N, PSI = 80, 0.125
LOAD = 0.6  # `--load` (descriptive dose response of the shared non-clock signal)


def cohort(seed: int, variant: str, load_sd: float = LOAD):
    import clocksync as cs
    from clocksync.simulate import Compartment, simulate
    wf = cs.gtex()
    load = load_sd * np.random.default_rng([seed, 7]).normal(0, 1, len(wf.genes))
    comps = {f"coupled{i}": Compartment(z=np.exp(0.4j * i), psi=PSI) for i in range(4)}
    comps.update({f"detached{i}": Compartment(z=1.0, psi=PSI, coupled=False) for i in range(2)})
    nonclock = {f"nonclock{i}": Compartment(z=0.0) for i in range(2)}
    if variant == "registered":
        a, _ = simulate(wf, comps, n=N, window_h=(0, 24), seed=seed)
        b, _ = simulate(wf, nonclock, n=N, window_h=(0, 24), seed=seed, shared_load=load)
        return pd.concat([a, b], ignore_index=True), wf
    a, _ = simulate(wf, {**comps, **nonclock}, n=N, window_h=(0, 24), seed=seed, shared_load=load)
    return a, wf


def one(seed: int, variant: str, shape: bool, load_sd: float = LOAD) -> pd.DataFrame:
    from clocksync.config import limit_threads
    limit_threads(1)
    from clocksync import anchors as A
    tab, wf = cohort(seed, variant, load_sd)
    cf = A.crossfit(tab, wf, n_splits=10, seed=seed, clock_shape=shape)
    return cf.frequency.rename("frequency").reset_index().assign(seed=seed, variant=variant,
                                                                no_anchor=float((cf.folds.anchors.map(len) == 0).mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--edges", choices=("shape", "pairing"), default="shape")
    ap.add_argument("--load", type=float, default=LOAD)
    ap.add_argument("--variants", nargs="*", default=["registered", "shared_everywhere"])
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    rows = Parallel(n_jobs=a.jobs)(delayed(one)(s, v, a.edges == "shape", a.load) for v in a.variants
                                   for s in range(a.seeds))
    f = pd.concat(rows, ignore_index=True)
    tag = a.edges if a.load == LOAD else f"{a.edges}_load{a.load:g}"
    f.to_csv(OUT / f"code_check_folds_{tag}.csv", index=False)
    f["kind"] = f.compartment.str.rstrip("0123456789")
    s = f.groupby(["variant", "kind"]).frequency.agg(["mean", "min", "max"]).reset_index()
    per = f.groupby(["variant", "compartment"]).frequency.mean()
    for v in a.variants:
        p = per[v]
        ok = (p[p.index.str.startswith("coupled")] >= 0.9).all() and (p[~p.index.str.startswith("coupled")] <= 0.1).all()
        s.loc[s.variant == v, "pass"] = ok
        print(v, "PASS" if ok else "FAIL", p.round(3).to_dict(), flush=True)
    s.to_csv(OUT / f"code_check_{tag}.csv", index=False)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
