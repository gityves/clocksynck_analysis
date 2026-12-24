"""A608 (registered in paper/docs/registered_experiments.md): when a cell type's clock departs from the donor's, do its outputs move round the
circle with it, or only along one direction, as a quality factor would move them?

d = x - beta h: departure of the own clock (h: other cells' clock, beta: takes the donor's shared time off completely). K = cov(y, d), a real
2 x 2 matrix. Clock: K = g cov(d), det K = g^2 det cov(d) > 0. Any single factor in the outputs, whatever its direction: rank 1, det K = 0.
det K has no noise bias when the outputs' noise is unrelated to d: the products of covariances cancel between its two terms.

    python a608.py power [--jobs 8]
    python a608.py score [--jobs 4]
"""
import argparse
import json
import sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A607_own_or_other_cells/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a607 as M  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, OVER = 608, 1.25
BRAIN = ("brain MSSM", "brain HBCC")
ALL = tuple(M.EVERYONE)
vec = lambda z: np.stack([z.real, z.imag])                                             # noqa: E731


def body_variance(R):
    """Variance of the donors' shared time in h of each cell type: weighted mean covariance of the other cell types' clocks with each other
    (neither gene noise nor their own departures enter)."""
    for i, r in enumerate(R):
        num = den = 0.0
        O = [o for o in R if o["atlas"] == r["atlas"] and o is not r and ("organ" not in r or o["organ"] != r["organ"])]
        for a in range(len(O)):
            for b in range(a + 1, len(O)):
                if "organ" in r and O[a]["organ"] == O[b]["organ"]:                   # A609: two tissues of one organ share more than the body's time
                    continue
                k = pd.Series(np.arange(len(O[b]["donor"])), index=O[b]["donor"]).reindex(O[a]["donor"]).to_numpy()
                ok = np.isfinite(k)
                w = O[a]["rel"] * O[b]["rel"]
                num += w * np.mean(O[a]["x"][ok] * np.conj(O[b]["x"][k[ok].astype(int)])).real
                den += w
        r["B"] = max(num / max(den, 1e-9), 1e-6)
        has = [np.isin(r["donor"], o["donor"]) * o["rel"] for o in O]
        q = [float(np.mean((v / np.maximum(sum(has), 1e-9)) ** 2)) for v in has]
        t = r["offset_h"] * 2 * np.pi / 24
        T = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        r["noiseh"] = T @ sum(v * o["noise2"] for v, o in zip(q, O)) @ T.T            # noise of h, turned with it
    return R


def matrices(r, W, over=1.0, col=0):
    """K = cov(y, d) and C = cov(d) (gene noise removed, each axis on its own) for each row of W: rows x 2 x 2, in units of the clock's variance."""
    scale = float(np.mean(np.abs(r["x"]) ** 2))
    x, h, y = vec(r["x"]), vec(r["h"]), vec(r["y"][:, col])
    cov = lambda a, b: np.einsum("rn,an,bn->rab", W, a, b) - np.einsum("rn,an->ra", W, a)[:, :, None] * np.einsum("rn,bn->rb", W, b)[:, None, :]      # noqa: E731
    D = np.trace(cov(x, h), axis1=1, axis2=2)
    beta = over * D / r["B"]
    K = cov(y, x) - beta[:, None, None] * cov(y, h)
    d = x[None] - beta[:, None, None] * h[None] if len(W) == 1 else None
    if d is None:
        return K / scale, None
    C = np.cov(d[0], bias=True) - r["noise2"] - beta[0] ** 2 * r["noiseh"]
    return K / scale, C / scale


det = lambda A: A[..., 0, 0] * A[..., 1, 1] - A[..., 0, 1] * A[..., 1, 0]              # noqa: E731
tr = lambda A: A[..., 0, 0] + A[..., 1, 1]                                             # noqa: E731


def reading(R, seed, n_boot=2000, companions=True):
    W = M.weights(R, n_boot, np.random.default_rng([SEED, seed]))
    n = np.array([len(r["donor"]) for r in R], float)
    n /= n.sum()
    o = dict(cell_types=len(R), donors=len({(r["atlas"], d) for r in R for d in r["donor"]}))
    for name, over in (("", 1.0), ("_over", OVER)):
        Kb = [matrices(r, w[1:], over)[0] for r, w in zip(R, W)]
        KC = [matrices(r, w[:1], over) for r, w in zip(R, W)]
        d0, db = sum(v * det(k[0])[0] for v, k in zip(n, KC)), sum(v * det(k) for v, k in zip(n, Kb))
        t0, tb = sum(v * tr(k[0])[0] for v, k in zip(n, KC)), sum(v * tr(k) for v, k in zip(n, Kb))
        dC, tC = sum(v * det(k[1]) for v, k in zip(n, KC)), sum(v * tr(k[1]) for v, k in zip(n, KC))
        o |= {"det" + name: d0, "det_lo" + name: np.quantile(db, .025), "det_hi" + name: np.quantile(db, .975), "p" + name: (1 + np.sum(db <= 0)) / (1 + len(db)),
              "trace" + name: t0, "trace_lo" + name: np.quantile(tb, .025), "gain" + name: t0 / tC}
        circ = lambda d, t: np.sign(d) * np.sqrt(np.abs(d) / max(dC, 1e-9)) / (t / tC)    # noqa: E731, B023
        o |= {"circularity" + name: circ(d0, t0), "circ_lo" + name: np.quantile(circ(db, tb), .025), "circ_hi" + name: np.quantile(circ(db, tb), .975)}
        if companions:
            P = R[0]["y"].shape[1]
            one = [w[:1] for w in W]
            c = np.array([sum(v * det(matrices(r, w, over, p)[0])[0] for v, r, w in zip(n, R, one)) for p in range(1, P)])
            o["companion_q975" + name] = np.quantile(c, .975)
    return {k: float(v) for k, v in o.items()}


def called(o, companions=True):
    return all(o["det_lo" + s] > 0 and (not companions or o["det" + s] > o["companion_q975" + s]) for s in ("", "_over"))


# ---- power --------------------------------------------------------------------------------------------------------------------------


def root(C):
    v, U = np.linalg.eigh((C + C.T) / 2)
    return U * np.sqrt(np.maximum(v, 0)) @ U.T, U[:, 1]


def simulate(R, truth, rng, link=.2, own=.35):
    """Observed donor tables, noise, covariance of the departures and of the shared time; link and own: gains read in A607. truth: `clock`,
    `line` (outputs follow the departure along its main axis only), `line 45` (45 degrees off it), `body` (not at all)."""
    cn = lambda n: (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)  # noqa: E731
    out = []
    for at in sorted({r["atlas"] for r in R}):
        Q = [r for r in R if r["atlas"] == at]
        ids = np.unique(np.concatenate([r["donor"] for r in Q]))
        pos = pd.Series(np.arange(len(ids)), index=ids)
        b = Q[0]["bodyroot"] @ rng.standard_normal((2, len(ids)))
        b = (b[0] + 1j * b[1])
        E = cn(len(ids))
        new = []
        for r in Q:
            i, v = pos[r["donor"]].to_numpy(), r["nuis"]
            d = r["droot"] @ rng.standard_normal((2, len(i)))
            u = r["axis"]
            if truth == "line 45":
                u = np.array([[1, -1], [1, 1]]) @ u / np.sqrt(2)
            t, C = np.sqrt(v["body"]) * b[i] + d[0] + 1j * d[1], r["droot"] @ r["droot"]
            if truth == "clock":
                m = own * d
            elif truth == "body":
                m = 0 * d
            else:
                m = np.outer(u, u @ d) * own * np.trace(C) / max(u @ C @ u, 1e-9)
            sig = link * np.sqrt(v["body"]) * b[i] + m[0] + 1j * m[1]
            rest = max(v["Y"] - np.mean(np.abs(sig) ** 2), .1 * v["Y"])
            e = r["noiseroot"] @ rng.standard_normal((2, len(i)))
            x = t + e[0] + 1j * e[1]
            y = sig + np.sqrt(rest * v["yshare"]) * E[i] + np.sqrt(rest * (1 - v["yshare"])) * cn(len(i))
            new.append(dict(atlas=at, cell=r["cell"], donor=r["donor"], rel=r["rel"], **({"organ": r["organ"]} if "organ" in r else {}), noise2=r["noise2"], x=x, q=np.abs(x) ** 2 - np.trace(r["noise2"]) * rng.chisquare(24, len(i)) / 24, y=y[:, None]))
        out += M.with_others(new)
    return body_variance(out)


def _one(task):
    limit_threads(1)
    R, truth, seed, *gains = task
    o = reading(simulate(R, truth, np.random.default_rng([SEED, seed]), *gains), seed, 300, False)
    return called(o, False), o["det"], o["circularity"]


def prepare(R):
    """Nuisance moments: departures' covariance and the shared time's shape. Outputs enter by their variance only."""
    body_variance(M.nuisances(R))
    for r in R:
        n = len(r["donor"])
        scale = float(np.mean(np.abs(r["x"]) ** 2))
        C = matrices(r, np.ones((1, n)) / n)[1] * scale
        r["droot"], r["axis"] = root(C)
        r["noiseroot"] = root(r["noise2"])[0]
        e = np.linalg.eigvalsh(r["noise2"])
        r["noiseshape"] = float(e[0] / e[1])
        r["nuis"]["body"] = float(np.mean(r["x"] * np.conj(r["h"])).real ** 2 / r["B"])
        ev = np.linalg.eigvalsh((C + C.T) / 2)
        r["round"] = float(max(ev[0], 0) / max(ev[1], 1e-9))
    for at in {r["atlas"] for r in R}:
        Q = [r for r in R if r["atlas"] == at]
        H = sum(np.cov(vec(r["h"]), bias=True) for r in Q)
        s = root(H / np.trace(H))[0]
        for r in Q:
            r["bodyroot"] = s
    return R


def stage_power(a):
    R = prepare(M.load(BRAIN, M.AXES, 1, 4))
    pd.DataFrame([dict(atlas=r["atlas"], cell=r["cell"], donors=len(r["donor"]), shape_minor_over_major=r["round"], noise_minor_over_major=r["noiseshape"], **r["nuis"]) for r in R]).to_csv(OUT / "power_inputs.csv", index=False)
    slim = [{k: v for k, v in r.items() if k not in ("x", "q", "h", "qh", "y")} for r in R]
    rows = []
    with Pool(a.jobs) as pl:
        for j, truth in enumerate(("clock", "line", "line 45", "body")):
            Z = pl.map(_one, [(slim, truth, 1000 * j + i) for i in range(200)], chunksize=5)
            rows.append(dict(truth=truth, called_circle=np.mean([z[0] for z in Z]), det_median=np.median([z[1] for z in Z]), det_sd=np.std([z[1] for z in Z]), circularity_median=np.median([z[2] for z in Z])))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "power.csv", index=False)
    k = T.set_index("truth").called_circle
    gate = dict(power=float(k["clock"]), false_calls=float(k[["line", "line 45", "body"]].max()))
    gate["passed"] = bool(gate["power"] >= .8 and gate["false_calls"] <= .05)
    (OUT / "gate.json").write_text(json.dumps(gate, indent=1))
    print(pd.read_csv(OUT / "power_inputs.csv").round(3).to_string(index=False), "\n", T.to_string(index=False), gate)


def stage_score(a):
    if not json.loads((OUT / "gate.json").read_text())["passed"]:
        sys.exit("gate not passed: not scored")
    rows = []
    for axes, no in ((M.AXES, False), (0, False), (M.AXES, True)):
        for name, atlases in (("healthy donors", BRAIN), ("all donors", ALL)):
            R = body_variance(M.load(atlases, axes, M.N_SETS, a.jobs, no))
            for part, Q in [("all", R)] + [(at, [r for r in R if r["atlas"] == at]) for at in atlases]:
                o = reading(Q, 1)
                rows.append(dict(set=name, part=part, axes=axes, without_NR1D1=no, called=called(o), **o))
                print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "a608.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("power", "score"))
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(exist_ok=True)
    globals()["stage_" + a.stage](a)
