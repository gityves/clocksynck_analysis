"""A475 Part 3 runtime: EM steps and the person-volume leverage of host fits on the clock genes and on three matched
gene sets (E1 GTEx table, 5 halvings), at the shipped tolerance (1e-10) and two looser ones. Aggregates only.

    python profile_em_tolerance.py
"""
import sys, time, importlib
sys.path.insert(0, "paper/exploratory/A470_compass_port_check/scripts"); sys.path.insert(0, "paper")
import numpy as np, clocksync as cs
from clocksync.config import limit_threads; limit_threads(4)
C = importlib.import_module("clocksync.compass"); F = importlib.import_module("clocksync._core.factor")
from clocksync import elasticity as E
import e_gtex as EG
t15, _ = EG.tissues15(); pb, don = EG.cohort(t15)
keep = don.index[don.group.isin(["fast", "ventilated"])]; pb, don = pb[pb.donor.isin(keep)], don.loc[keep]
wf = cs.waveform.gtex(); sets, _ = C._gene_sets(pb, wf, 20, 0)
orig = F.fit
ROWS = []
for name, w in [("clock", wf)] + [(f"m{i}", sets["matched"][i]) for i in range(3)]:
    ds = cs.Dataset(pb, anchors=t15, donors=don, waveform=w)
    out = {}
    for tol in (1e-10, 1e-8, 1e-7):
        its = []
        def f2(*a, **k):
            k["tol"] = tol; r = orig(*a, **k); its.append((r.n_iter if hasattr(r, "n_iter") else getattr(r, "it", None), r.converged)); return r
        F.fit = f2
        t0 = time.time(); lev = C._leverage(ds, 5, 0, 0)[0]; dt = time.time() - t0
        F.fit = orig
        out[tol] = lev
        ROWS.append(dict(set=name, tol=tol, leverage=lev, seconds=round(dt, 1), em_steps_median=float(np.median([i[0] for i in its])), em_steps_max=int(max(i[0] for i in its)), converged=f"{sum(i[1] for i in its)}/{len(its)}")); print(ROWS[-1], flush=True)

import pandas as pd  # noqa: E402
pd.DataFrame(ROWS).to_csv("paper/exploratory/A475_compass_port_followup/output/profile_em_tolerance.csv", index=False)
