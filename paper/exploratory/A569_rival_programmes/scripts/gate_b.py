"""A569 Part B (descriptive): do the shared-time gate and coupling accept a one-arm programme shared by the donor's compartments?
Four compartments, all anchors; no clock (or a clock, or gene noise only). output/gate_b.csv, gate_b_rates.csv"""
import itertools
import warnings

import numpy as np
import pandas as pd
import rival as R
import clocksync as cs
from clocksync.config import limit_threads
from clocksync.simulate import Compartment, simulate
from joblib import Parallel, delayed

NAMES = [f"k{i}" for i in range(4)]


def one(kind, n, strength, seed):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    # one loading per gene, one factor per donor: the morning arm (reference amplitudes / sqrt 2) without any clock
    load = strength / np.sqrt(2) * R.AMP * R.MORNING if kind == "morning arm" else None
    table, _ = simulate(R.A.WF, {k: Compartment(z=1.0, psi=0.0) for k in NAMES}, n=n, amplitude=strength if kind == "clock" else 0.0, tau=0.25,
                        shared_load=load, seed=int(np.random.SeedSequence([5692, ("nothing", "clock", "morning arm").index(kind), n, int(10 * strength), seed]).generate_state(1)[0]))
    d = cs.Dataset(table, anchors=NAMES)
    g = d.gate(n_perm=200, seed=seed)
    out = dict(kind=kind, n=n, strength=strength, seed=seed, p_pairing=g.p_pairing, p_acrophase=g.p_acrophase, passes=bool(g.passes))
    try:
        out["coupling"] = float(d.fit(n_boot=0, gate=False, force=True).table.coupling.median())
    except Exception as e:  # noqa: BLE001 - reported in the table
        out["error"] = f"{type(e).__name__}: {e}"[:120]
    return out


if __name__ == "__main__":
    jobs = [(k, n, s, i) for k, n, s in itertools.product(("nothing", "clock", "morning arm"), (40, 100), (0.5, 1.0)) for i in range(100)]
    d = pd.DataFrame(Parallel(4)(delayed(one)(*j) for j in jobs))
    d.to_csv(R.OUT / "gate_b.csv", index=False)
    r = d.groupby(["kind", "n", "strength"]).agg(gate_passes=("passes", "mean"), pairing=("p_pairing", lambda p: (p < 0.05).mean()),
                                                 shape=("p_acrophase", lambda p: (p < 0.05).mean()), coupling=("coupling", "median"))
    r.to_csv(R.OUT / "gate_b_rates.csv")
    print(r.round(3).to_string())
    if "error" in d:
        print(d.error.value_counts().head())
