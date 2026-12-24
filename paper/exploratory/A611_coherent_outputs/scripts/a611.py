"""A611 (registered in paper/docs/registered_experiments.md): are the output genes of a bulk tissue coherent inside its cell types, in the pattern
their bulk hours predict, and does the state they give go with the clock of the same cells? No hours, no other cell type needed.

    coherence   variance over donors that the outputs share in the predicted pattern (noise of single genes removed) / mean variance of a gene
    own clock   Re E[y x*] / E|x|^2 without noise: outputs' state per unit of the clock of the same cells
    others      the same against the mean clock of the donor's other cell types (the reference of A610)
Pooled over tissue x cell type, weight = donors. References: the same genes with their hours exchanged; other genes of the same level.

    python a611.py power       # matched genes with a planted rhythm; the real lists are not read
    python a611.py score
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A610_outputs_cell_types/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a610 as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_BOOT, MIN_GENES = 611, 200, 1000, 20


def prepare(axes):
    """Per tissue x cell type: expression with cell-mix axes removed, clock x, clock of the other cells h, the tissue's outputs w. The axes come from one
    half of the genes, matched genes from the other half, so that neither the outputs nor their references shape the axes."""
    U0, (own, _) = A.units(0), A.programmes()
    out = []
    for t, a in A.TISSUES.items():
        P, V = own[t], []
        for u in (u for u in U0 if u["atlas"] == a):
            X = u["X"]
            free = np.array([g for g in X.y.columns if g not in C.EXCLUDED and g not in P.index])
            half = np.random.default_rng([SEED, 1]).random(len(free)) < .5
            Y = X.without_axes(min(axes, len(X.y) // 8), exclude=set(P.index) | set(free[half]), labels=u["lab"])
            clock = C.restrict(C.CLOCK, set(X.counts.index[X.counts >= 3]))
            x, s = C._set_terms(Y, clock, u["lab"])
            V.append({**u, "X": Y, "x": x, "sx": float(s.mean()), "s": s, "rel": float(max(s.mean(), 0) / np.mean(np.abs(x) ** 2)), "pool": X.level[free[half]].sort_values(), "tissue": t})
        for u, h in zip(V, A.others(V)):
            g = [k for k in P.index if k in u["X"].y.columns and u["X"].counts[k] >= 3]
            if len(g) >= MIN_GENES and u["rel"] >= .1:
                out.append({**u, "h": h[:, 0], "w": Waveform(tuple(g), P.amp[g].to_numpy(float), P.hour[g].to_numpy(float) * C.W24, name="outputs")})
    return out


def matched(u, rng):
    lev, used = u["pool"], []
    for p in np.searchsorted(lev.to_numpy(), u["X"].level[list(u["w"].genes)].to_numpy()):
        g = lev.index[int(np.clip(p + rng.integers(-40, 41), 0, len(lev) - 1))]
        while g in used:
            g = lev.index[int(np.clip(p + rng.integers(-60, 61), 0, len(lev) - 1))]
        used.append(g)
    return Waveform(tuple(used), u["w"].amp, u["w"].psi, name="matched")


def terms(u, w, X=None):
    """Per donor: shared outputs' variance, outputs x clock, outputs x others' clock; and the mean variance of a gene."""
    X = X or u["X"]
    y, q = C._set_terms(X, w, u["lab"])
    v = C._centre(X.y[list(w.genes)].to_numpy(float), u["lab"])
    return q, np.real(y * np.conj(u["x"])), np.real(y * np.conj(np.nan_to_num(u["h"]))), float(np.mean(v**2))


def pool(U, R, W=None):
    """draws x (coherence, own, others); W: per unit draws x donors."""
    num, den = np.zeros((3, 1 if W is None else len(W[0]))), np.zeros((3, 1 if W is None else len(W[0])))
    for i, (u, (q, p, o, v)) in enumerate(zip(U, R)):
        w = np.ones((1, len(q))) if W is None else W[i]
        k = np.isfinite(u["h"])
        m = lambda z: w @ z                                                            # noqa: E731, B023
        num[0] += m(q)
        den[0] += v * w.sum(1)
        num[1] += m(p)
        den[1] += max(u["sx"], 0) * w.sum(1)
        num[2] += w[:, k] @ o[k]
        den[2] += w[:, k] @ (np.real(u["x"] * np.conj(np.nan_to_num(u["h"])))[k])        # per unit of what the cells' own clock shares with the others'
    return (num / den).T


def stage_power(_):
    U, rng, rows = prepare(A.AXES), np.random.default_rng([SEED, 2]), []
    pd.DataFrame([dict(tissue=u["tissue"], cell=u["cell"], donors=len(u["x"]), clock_reliability=u["rel"], genes=len(u["w"].genes)) for u in U]).to_csv(OUT / "power_units.csv", index=False)
    null = np.array([pool(U, [terms(u, matched(u, rng)) for u in U])[0] for _ in range(N_SETS)])
    crit = np.quantile(null, .95, axis=0)
    for gain in (0., .15, .3, .5):
        d = []
        for _ in range(60):
            R = []
            for u in U:
                w = matched(u, rng)
                x = u["x"] * np.sqrt(u["rel"])
                y = u["X"].y[list(w.genes)] + gain * np.c_[x.real, x.imag] @ w.X.T
                R.append(terms(u, w, C.Expression(y.astype(np.float32), u["X"].level, u["X"].counts)))
            d.append(pool(U, R)[0])
        d = np.array(d)
        rows.append(dict(planted=gain, coherence=d[:, 0].mean(), own=d[:, 1].mean(), others=d[:, 2].mean(), found_coherence=np.mean(d[:, 0] > crit[0]), found_own=np.mean(d[:, 1] > crit[1]), found_others=np.mean(d[:, 2] > crit[2])))
        print(rows[-1], flush=True)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "power.csv", index=False)
    g = dict(units=len(U), critical=crit.tolist(), coherence=bool(T.found_coherence[2] >= .8 and T.found_coherence[0] <= .1), own=bool(T.found_own[2] >= .8 and T.found_own[0] <= .1))
    (OUT / "gate.json").write_text(json.dumps(g, indent=1))
    print(g)


def stage_score(_):
    gate, rows, cells = json.loads((OUT / "gate.json").read_text()), [], []
    for axes in (A.AXES, 0):
        U, rng = prepare(axes), np.random.default_rng([SEED, 3, axes])
        W = []
        for u in U:
            n = np.zeros((N_BOOT, len(u["x"])))
            for s in np.unique(u["lab"]):
                m = np.flatnonzero(u["lab"] == s)
                n[:, m] = rng.multinomial(len(m), np.ones(len(m)) / len(m), N_BOOT)
            W.append(n)
        R = [terms(u, u["w"]) for u in U]
        S = [[terms(u, C.shuffled_programmes(u["w"], 1, rng)[0]) for u in U] for _ in range(N_SETS)]
        M = [[terms(u, matched(u, rng)) for u in U] for _ in range(N_SETS)]
        groups = {"all": range(len(U)), **{f: [i for i, u in enumerate(U) if u["family"] == f] for f in sorted({u["family"] for u in U})}, **{t: [i for i, u in enumerate(U) if u["tissue"] == t] for t in A.TISSUES}}
        for name, ix in groups.items():
            ix = list(ix)
            if not ix:
                continue
            f = lambda r, w=None: pool([U[i] for i in ix], [r[i] for i in ix], w)        # noqa: E731, B023
            o, b = f(R)[0], f(R, [W[i] for i in ix])
            s, m = np.array([f(r)[0] for r in S]), np.array([f(r)[0] for r in M])
            for j, k in enumerate(("coherence", "own", "others")):
                rows.append(dict(axes=axes, group=name, units=len(ix), donors=sum(len(U[i]["x"]) for i in ix), reading=k, value=o[j], lo=np.nanquantile(b[:, j], .025), hi=np.nanquantile(b[:, j], .975), shuffled_q95=np.quantile(s[:, j], .95),
                                 p_shuffled=(1 + np.sum(s[:, j] >= o[j])) / (1 + N_SETS), matched_median=np.median(m[:, j]), matched_q95=np.quantile(m[:, j], .95), p_matched=(1 + np.sum(m[:, j] >= o[j])) / (1 + N_SETS), gate=gate.get(k, None) if name == "all" else None))
        for i, u in enumerate(U):
            v = pool([u], [R[i]])[0]
            cells.append(dict(axes=axes, tissue=u["tissue"], cell=u["cell"], donors=len(u["x"]), genes=len(u["w"].genes), clock_reliability=u["rel"], coherence=v[0], coherence_matched_q95=np.quantile([pool([u], [m[i]])[0][0] for m in M], .95),
                              own=v[1], own_matched_q95=np.quantile([pool([u], [m[i]])[0][1] for m in M], .95), others=v[2]))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "a611.csv", index=False)
    pd.DataFrame(cells).to_csv(OUT / "a611_cells.csv", index=False)
    pd.set_option("display.width", 220)
    print(T.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("power", "score"))
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(4)
    globals()["stage_" + a.stage](a)
