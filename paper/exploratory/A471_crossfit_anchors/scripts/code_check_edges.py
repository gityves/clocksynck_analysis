"""A471 stage 0b: the four edge tests of `clocksync.anchors.coherent_set` under a donor-level non-clock signal, full day
and hospital hours (registered in the stage-0b note before running).

Simulation: n 80 donors, eight compartments (four coupled to one host, coupling 0.8: |z| 1, psi 0.125; two detached,
own clock at a random phase; two without clock), 14 clock genes plus 200 non-clock genes (zero clock amplitude, mesors
drawn from the clock genes' so that expression-matched companions exist). A donor-level non-clock signal (random
loading on all 214 genes, sd `load`) is carried by every compartment. Designs: full day (0-24 h) and hospital hours
(08-18 h, jitter 1 h, `simulate`'s default). Per cell: 20 seeds x `crossfit` with 10 splits (20 folds).

    python code_check_edges.py [--seeds 20] [--jobs 16]
Outputs: output/code_check_edges_folds.csv (edges, design, load, seed, compartment, frequency),
output/code_check_edges.csv (per edges x design x load: mean frequency by kind) and output/code_check_edges_pass.csv.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

OUT = Path(__file__).resolve().parents[1] / "output"
N, PSI, N_NC = 80, 0.125, 200
LOADS = (0.0, 0.15, 0.3, 0.45, 0.6)
DESIGNS = {"full_day": (0.0, 24.0), "hospital_hours": (8.0, 18.0)}
EDGES = ("pairing", "shape", "rotation", "companion", "companion_raw", "companion_rot")  # last two: post hoc, descriptive


def cohort(seed: int, design: str, load_sd: float):
    import clocksync as cs
    from clocksync.simulate import Compartment, simulate
    from clocksync.waveform import Waveform
    wf = cs.gtex()
    r = np.random.default_rng([seed, 11])
    nc = tuple(f"NCG{i:03d}" for i in range(N_NC))
    big = Waveform(wf.genes + nc, np.r_[wf.amp, np.zeros(N_NC)], np.r_[wf.psi, r.uniform(0, 2 * np.pi, N_NC)],
                   np.r_[wf.mesor, r.choice(wf.mesor, N_NC) + r.normal(0, 0.3, N_NC)], None, "sim+noncklock")
    comps = {f"coupled{i}": Compartment(z=np.exp(0.4j * i), psi=PSI) for i in range(4)}
    comps.update({f"detached{i}": Compartment(z=1.0, psi=PSI, coupled=False) for i in range(2)})
    comps.update({f"nonclock{i}": Compartment(z=0.0) for i in range(2)})
    load = load_sd * r.normal(0, 1, len(big.genes)) if load_sd > 0 else None
    t, _ = simulate(big, comps, n=N, window_h=DESIGNS[design], seed=seed, shared_load=load)
    return t, wf


def one(edges: str, design: str, load_sd: float, seed: int) -> pd.DataFrame:
    import warnings
    from clocksync.config import limit_threads
    limit_threads(1)
    from clocksync import anchors as A
    tab, wf = cohort(seed, design, load_sd)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cf = A.crossfit(tab, wf, n_splits=10, seed=seed, edges=edges)
    return cf.frequency.reset_index().assign(edges=edges, design=design, load=load_sd, seed=seed,
                                             no_anchor=float((cf.folds.anchors.map(len) == 0).mean()))


def verdict(per: pd.DataFrame) -> pd.DataFrame:
    """Registered pass rule per edges: both designs; sd <= 0.3: coupled >= 0.9 (hospital hours >= 0.8), others <= 0.1;
    sd 0.45 / 0.6: others <= 0.1."""
    rows = []
    for e, g in per.groupby("edges"):
        ok = True
        for (d, L), c in g.groupby(["design", "load"]):
            f = c.set_index("compartment").frequency
            cp, other = f[f.index.str.startswith("coupled")], f[~f.index.str.startswith("coupled")]
            need = 0.8 if d == "hospital_hours" else 0.9
            cell = (other <= 0.1).all() and ((cp >= need).all() if L <= 0.3 else True)
            rows.append(dict(edges=e, design=d, load=L, cell_pass=cell, coupled_min=cp.min(), other_max=other.max()))
            ok &= cell
        rows.append(dict(edges=e, design="all", load=np.nan, cell_pass=ok,
                         coupled_min=g[g.compartment.str.startswith("coupled")].frequency.mean(), other_max=np.nan))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    cells = [(e, d, L, s) for e in EDGES for d in DESIGNS for L in LOADS for s in range(a.seeds)]
    f = pd.concat(Parallel(n_jobs=a.jobs, verbose=5)(delayed(one)(*c) for c in cells), ignore_index=True)
    f.to_csv(OUT / "code_check_edges_folds.csv", index=False)
    per = f.groupby(["edges", "design", "load", "compartment"]).frequency.mean().reset_index()
    per["kind"] = per.compartment.str.rstrip("0123456789")
    summ = per.groupby(["edges", "design", "load", "kind"]).frequency.mean().unstack("kind").reset_index()
    summ = summ.merge(f.groupby(["edges", "design", "load"]).no_anchor.mean().reset_index())
    summ.to_csv(OUT / "code_check_edges.csv", index=False)
    v = verdict(per)
    v.to_csv(OUT / "code_check_edges_pass.csv", index=False)
    print(summ.round(3).to_string(index=False))
    print(v[v.design == "all"].to_string(index=False))


if __name__ == "__main__":
    main()
