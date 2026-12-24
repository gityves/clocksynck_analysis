"""A609 (registered in paper/docs/registered_experiments.md): A608 between organs. GTEx: when an organ's clock departs from the body's time, do its
outputs move round the circle with it, or along one direction as tissue quality would move them? Hours of death not used; aggregates only.

    python a609.py power [--jobs 8]
    python a609.py score
"""
import argparse
import json
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / f) for f in ("A608_circle_or_line/scripts", "A607_own_or_other_cells/scripts", "A583_own_or_body/scripts")] + [str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a583 as G  # noqa: E402
import a607 as M  # noqa: E402
import a608 as Z  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, GROUPS = 609, ("sudden", "icu", "slow")


def load(group, axes, sets):
    from common import gtex
    warnings.filterwarnings("ignore")
    pb, don = gtex.load(hardy=G.GROUPS[group], genes="all", require_tod=False, min_donors=G.MIN_DONORS)
    pb = pb[~pb.compartment.str.startswith(G.SKIP)]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth", "stratum", "n_cells")])
    genes, shared, R = list(cols[~cols.duplicated(keep=False)]), C.shared_programme(), []
    for j, t in enumerate(sorted(pb.compartment.unique())):
        r = pb[pb.compartment == t].set_index("donor")
        X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.index, ["age", "male", "ischaemic_h"]])
        w, z = C.restrict(shared, X.level.index), np.zeros(len(r))
        Y = X.without_axes(min(axes, len(r) // 8), exclude=w.genes)
        x, q = C._set_terms(Y, C.CLOCK, z)
        rel = float(q.mean() / np.mean(np.abs(x) ** 2))
        if rel < M.MIN_REL:
            continue
        y = np.array([C._set_terms(Y, v, z)[0] for v in (w, *C.matched_programmes(X, w, sets, [SEED, j]))]).T
        R.append(dict(atlas="gtex", cell=t, organ=G.organ(t), donor=r.index.astype(str).to_numpy(), x=x, q=q, y=y, rel=rel, noise2=C.state_covariance(Y, C.CLOCK, z)[1], genes=len(w.genes), clock_genes=14))
    return M.with_others(R)


def link(group):
    """Outputs per unit of the body's time, median over tissues (A583, seen)."""
    t = pd.read_csv(HERE.parents[2] / f"A583_own_or_body/output/tissues_{group}_shared.csv")
    return float(t["R"].abs().median())


def shared_time(R, W, n):
    """The same reading of the outputs against the body's time h (positive control)."""
    d, t, c = 0, 0, 0
    for v, r, w in zip(n, R, W):
        s = np.mean(np.abs(r["x"]) ** 2)
        cov = lambda a, b, w: np.einsum("rn,an,bn->rab", w, a, b) - np.einsum("rn,an->ra", w, a)[:, :, None] * np.einsum("rn,bn->rb", w, b)[:, None, :]      # noqa: E731
        k = cov(Z.vec(r["y"][:, 0]), Z.vec(r["h"]), w) / s
        d, t = d + v * Z.det(k), t + v * Z.tr(k)
        c = c + v * np.array([Z.det(cov(Z.vec(r["y"][:, p]), Z.vec(r["h"]), w[:1]) / s)[0] for p in range(1, r["y"].shape[1])])
    return dict(shared_det=float(d[0]), shared_det_lo=float(np.quantile(d[1:], .025)), shared_companion_q975=float(np.quantile(c, .975)), shared_trace=float(t[0]))


def stage_power(a):
    gate, rows = {}, []
    for g in GROUPS:
        R = Z.prepare(load(g, M.AXES, 1))
        pd.DataFrame([dict(tissue=r["cell"], donors=len(r["donor"]), shape=r["round"], noise_shape=r["noiseshape"], **r["nuis"]) for r in R]).to_csv(OUT / f"power_inputs_{g}.csv", index=False)
        slim = [{k: v for k, v in r.items() if k not in ("x", "q", "h", "qh", "y")} for r in R]
        k, L = {}, link(g)
        with Pool(a.jobs) as pl:
            for j, truth in enumerate(("clock", "line", "line 45", "body")):
                S = pl.map(Z._one, [(slim, truth, 1000 * j + i, L, L) for i in range(100)], chunksize=5)
                k[truth] = float(np.mean([s[0] for s in S]))
                rows.append(dict(group=g, tissues=len(R), link=L, truth=truth, called_circle=k[truth], det_median=np.median([s[1] for s in S]), det_sd=np.std([s[1] for s in S]), circularity=np.median([s[2] for s in S])))
                print(rows[-1], flush=True)
        gate[g] = dict(power=k["clock"], false_calls=max(k["line"], k["line 45"], k["body"]))
        gate[g]["passed"] = bool(gate[g]["power"] >= .8 and gate[g]["false_calls"] <= .05)
    pd.DataFrame(rows).to_csv(OUT / "power.csv", index=False)
    (OUT / "gate.json").write_text(json.dumps(gate, indent=1))
    print(json.dumps(gate, indent=1))


def stage_score(_):
    gate, rows = json.loads((OUT / "gate.json").read_text()), []
    for g in GROUPS:
        if not gate[g]["passed"]:
            continue
        for axes in (M.AXES, 0):
            R = Z.body_variance(load(g, axes, M.N_SETS))
            o = Z.reading(R, SEED)
            n = np.array([len(r["donor"]) for r in R], float)
            W = M.weights(R, 2000, np.random.default_rng([SEED, 2]))
            rows.append(dict(group=g, axes=axes, called=Z.called(o), **o, **shared_time(R, W, n / n.sum())))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "a609.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("power", "score"))
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(exist_ok=True)
    globals()["stage_" + a.stage](a)
