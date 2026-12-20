"""A533 power diagnostic (after the registered power note, before any real statistic; simulation only): does the per-gene
estimator escape the attenuation of the matched estimator by gene-private variation shared by spliced and unspliced counts?
Same simulator and blindness guard as `a533_power.py`; per-gene lead (`clocksync.lead.pergene_lead`, leave-gene-out spliced
state), 500 permutations, 300 bootstrap resamples within stratum, 100 replicates. Output ../output/power_pergene/."""
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a533_power as A  # noqa: E402
from clocksync import lead as L  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = A.OUT.parent / "power_pergene"
N_REP, N_PERM, N_BOOT = 100, 500, 300
SCEN = [("stroma", "C1"), ("cancer", "C1"), ("cancer", "C0.6"), ("cancer", "S0"), ("cancer", "S0p")]


def pergene_on(sim, real, perm, boot):
    if not isinstance(sim, A.Sim):
        raise RuntimeError("blindness guard")
    ys = L.log_fractions(sim.s, real.ds, real.Z)
    yu = L.log_fractions(sim.u, real.du, real.Z)
    return L.pergene_lead(ys, yu, sim.s, A.WF, perm, boot)[0]


def task(t):
    name, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    U = UNITS[name]
    rng = np.random.default_rng([533, 99, list(UNITS).index(name), rep])
    strata = U["cancer"].strata
    perm, boot = L.permutations(strata, rng, N_PERM), L.bootstrap(strata, rng, N_BOOT)
    rows = []
    for comp, kind in SCEN:
        r = pergene_on(A.simulate(U[comp], kind, 1.0, rng), U[comp], perm, boot)
        rows.append(dict(unit=name, rep=rep, compartment=comp, scenario=kind, **r.as_dict()))
    return rows


def init(u):
    global UNITS
    UNITS = u


if __name__ == "__main__":
    units = A.load_units()
    with Pool(4, initializer=init, initargs=(units,)) as pool:
        R = pd.DataFrame([r for rows in pool.map(task, [(n, k) for n in units for k in range(N_REP)]) for r in rows])
    OUT.mkdir(parents=True, exist_ok=True)
    R.to_csv(OUT / "replicates.csv", index=False)
    R["h1"] = (R.gate_p < .05) & (R.lo > 0) & (R.hi < 6)
    R["eq"] = (R.lo > -.5) & (R.hi < .5)
    S = R.groupby(["unit", "compartment", "scenario"]).agg(median_lead=("delta", "median"), median_width=("hi", lambda h: 0),
                                                        pass_h1=("h1", "mean"), pass_eq=("eq", "mean"))
    S["median_width"] = (R.hi - R.lo).groupby([R.unit, R.compartment, R.scenario]).median()
    S.to_csv(OUT / "summary.csv")
    print(S.round(3).to_string())
