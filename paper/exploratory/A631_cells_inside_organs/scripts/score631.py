"""A631, scoring. Atlases, cell types and errors of the strengths come from the planted runs (`power631.py`, ../output/readable.csv), fixed before.

    python score631.py [--blind]       # ../output/{score,sizes,sets}.csv; --blind: donors' states exchanged for the genes, strengths real (output/blind/)
"""
import argparse
import time
import warnings

import inside as I
import numpy as np
import pandas as pd

from clocksync.config import limit_threads

N, SETS = 9999, 99


def row(t, **k):
    e, lo, hi, p = t.read() if t is not None else (np.nan,) * 4
    return dict(k, s=e, low=lo, high=hi, p=p)


def without(x, X):
    """Strengths of an atlas with a linear effect of the columns X taken out (slopes learned over all atlases, levels per atlas)."""
    y = np.concatenate([v - v.mean() for v in x.values()])
    Z = np.concatenate([X[n] - X[n].mean(0) for n in x])
    b = np.linalg.lstsq(Z, y, rcond=None)[0]
    return {n: v - (X[n] - X[n].mean(0)) @ b for n, v in x.items()}


def main(blind):
    out = I.OUT / "blind" if blind else I.OUT
    out.mkdir(exist_ok=True)
    e = pd.read_csv(I.OUT / "readable.csv").query("used")
    good, rng, rows = list(e.atlas.unique()), np.random.default_rng([631, 1]), []
    A = {n: I.Atlas(n, I.ATLASES.index(n), sets=0 if blind else SETS) for n in good}
    names = {n: a.cells() for n, a in A.items()}
    error = {n: e.set_index(["atlas", "cell"]).error.loc[n].reindex(names[n]).to_numpy() for n in good}
    order = {n: np.random.default_rng([631, 2, k]).permutation(len(a.donors)) if blind else None for k, (n, a) in enumerate(A.items())}
    clock = {n: a.read(genes={}) for n, a in A.items()}
    R = {n: a.read(order=order[n]) for n, a in A.items()}
    x = {n: I.Q.calibrated(clock[n]["strength"], error[n]) for n in good}
    c = {n: I.size(R[n], "excess") for n in good}
    perm = I.families(names, good, N, rng)

    def add(what, x=x, c=c, perm=perm, use=good, **k):
        rows.append(row(I.slope({n: (x[n], c[n]) for n in use}, perm), reading=what, atlases=len(use), cells=int(sum(np.isfinite(x[n]).sum() for n in use)), **k))
        print({k: round(v, 3) if isinstance(v, float) else v for k, v in rows[-1].items()}, flush=True)

    add("main")
    add("main, cell types exchanged in each atlas on its own", perm={n: I.Q.exchanges(len(names[n]), N, rng) for n in good})
    add("genes that are not daily", c={n: I.size(R[n], "other") for n in good})
    add("daily genes above their own error only", c={n: I.size(R[n], "daily") for n in good})
    D = {n: np.array([[u["depth"], u["n_cells"]] for u, k in zip(a.u, a.clear) if k]) for n, a in A.items()}
    add("strength at equal depth and number of cells", x=without(x, D))
    add("depth in place of the strength", x={n: (D[n][:, 0] - D[n][:, 0].mean()) for n in good})
    level = I.LEVEL
    I.LEVEL = np.log(.5)
    add("genes at half of the highest level or more", c={n: I.size(a.read(order=order[n]), "excess") for n, a in A.items()})
    I.LEVEL = level
    for n in good:
        add(f"without {n}", use=[m for m in good if m != n])
    for n in good:
        add(f"{n} alone", use=[n], perm={n: I.Q.exchanges(len(names[n]), N, rng)})
    fam = {n: np.array([I.F.family(n, k) for k in names[n]]) for n in good}
    for f in ("fibroblast", "endothelium", "macrophage"):
        add(f"without {f}", x={n: np.where(fam[n] == f, np.nan, x[n]) for n in good})
    pd.DataFrame(rows).to_csv(out / "score.csv", index=False)
    pd.DataFrame([dict(atlas=n, cell=names[n][j], family=fam[n][j], strength=np.exp(x[n][j] - x[n].mean()), size=np.exp(I.Q.U[np.argmax(c[n][j])]), floor=R[n]["floor"][j], genes=int(np.isfinite(R[n]["B2"]["daily"][:, j]).sum()))
                  for n in good for j in range(len(names[n]))]).to_csv(out / "sizes.csv", index=False)
    if blind:
        return
    small, got = {n: p[:1000] for n, p in perm.items()}, []                            # sets of genes in place of the clock: states, strengths and sizes all read with them
    for k in range(-1, SETS):
        b = {}
        for n, a in A.items():
            r = a.read(w=I.C.CLOCK if k < 0 else a.sets[k])
            b[n] = (I.Q.calibrated(r["strength"], r["error"]), I.size(r, "excess"))
        got.append(row(I.slope(b, small), set="clock" if k < 0 else k, spread=float(np.sqrt(np.mean([np.var(v[0], ddof=1) for v in b.values()])))))
        if k % 20 == 0:
            print(got[-1], flush=True)
    g = pd.DataFrame(got)
    g.to_csv(out / "sets.csv", index=False)
    s = g.s[1:]
    print(f"clock {g.s[0]:.2f}; sets: median {s.median():.2f}, 5 to 95 % {s.quantile(.05):.2f} to {s.quantile(.95):.2f}; p = {(1 + (s >= g.s[0]).sum()) / (1 + len(s)):.3f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--blind", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(6)
    t0 = time.time()
    main(a.blind)
    print(f"{time.time() - t0:.0f} s")
