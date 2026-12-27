"""A626, power before scoring: the donors' clock states are exchanged within strata, so no real link is read. What a programme kept in full adds to the evidence is
known from the bulk (`Reading.full`), so power needs no planting: evidence of exchanged donors + the part kept x what the whole programme would add.

    python power626.py [--null 4000]          # ../output/{power,power_sets,power_units}.csv
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import link as K  # noqa: E402
import reference as R  # noqa: E402
import settings as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, KEPT = HERE.parents[1] / "output", (.15, .3, .5, 1.0)
READINGS = {"made here": dict(low=K.MAIN), "made here among others": dict(low=.15, high=K.MAIN)}
SETS = {"kind of cell": lambda v: K.family(v.cell), "setting": lambda v: v.u.setting, "setting and kind": lambda v: f"{v.u.setting} | {K.family(v.cell)}", "all": lambda v: "all"}


def null_T(V, n, seed):
    """draws x readings: evidence of exchanged states (one exchange for all readings)."""
    units = [v.u for v in V]
    return np.array([[v.T(h) for v, h in zip(V, K.states(units, np.random.default_rng([626, seed, r])))] for r in range(n)])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--null", type=int, default=4000)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(4)
    pd.set_option("display.width", 220), pd.set_option("display.max_rows", 200)
    B = R.Bulk()
    print("bulk ready", flush=True)
    U = W.units()
    rows, sets, one = [], [], []
    for name, kw in READINGS.items():
        for kind in ("body", "hour"):
            V = K.readings(U, B, kind, **kw)
            T0, T1 = null_T(V, a.null, 1), null_T(V, a.null // 4, 2)
            for s, by in SETS.items():
                P = K.Pool(V, T0, by)
                E, names = P.expected(), list(P.sets)
                o = np.sort(P.null, 0)
                for k in KEPT:
                    z = P.z(T1) + k * E
                    p = np.stack([1 - np.searchsorted(o[:, i], z[:, i]) / (a.null + 1) for i in range(len(names))], 1)
                    rows += [dict(genes=name, reference=kind, sets=s, set=c, kept=k, one=float((p[:, i] < .05).mean()), strict=float((p[:, i] < .05 / 12).mean())) for i, c in enumerate(names)]
                sets += [dict(genes=name, reference=kind, sets=s, set=c, units=len(i), donors=sum(len(V[n].u.donor) for n in i), n_genes=len(set().union(*[set(V[n].genes) for n in i])), expected=E[m]) for m, (c, i) in enumerate(P.sets.items())]
            one += [dict(genes=name, reference=kind, atlas=v.u.atlas, setting=v.u.setting, organ=v.u.organ, cell=v.u.cell, donors=len(v.u.donor), n_genes=len(v.j), full=v.full, expected=v.full / s) for v, s in zip(V, T0.std(0))]
            q = pd.DataFrame(rows)
            q = q[(q.genes == name) & (q.reference == kind)].pivot(index=["sets", "set"], columns="kept", values="strict").add_prefix("power_")
            t = pd.DataFrame(sets)
            t = t[(t.genes == name) & (t.reference == kind)].set_index(["sets", "set"]).join(q)
            print(name, "|", kind, "\n", t[t.expected > 1.5].drop(columns=["genes", "reference"]).sort_values(["sets", "expected"], ascending=False).round(2).to_string(), flush=True)
    pd.DataFrame(rows).to_csv(OUT / "power.csv", index=False), pd.DataFrame(sets).to_csv(OUT / "power_sets.csv", index=False), pd.DataFrame(one).to_csv(OUT / "power_units.csv", index=False)
