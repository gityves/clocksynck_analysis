"""A628, post hoc (written after the registered result, to read it): do daily genes swing more at all where the organ's clock is stronger? Without that, "supporting
cells swing the same everywhere" would say nothing about cells.

    python post628.py      # ../output/post_slopes.csv, post_sizes.csv

- the 14 clock genes, read like any other genes (does the estimator find the strength it is set against? expected s = 1);
- genes that everybody makes (no kind of cell makes half of the mRNA), all together: they swing as the organ's cells do on average;
- these minus the genes of the supporting cells, organ by organ, on the same exchanges.
"""
import sys
import time
import warnings
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import loud as Q  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import power628 as W  # noqa: E402
import score628 as S628  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, N, ALL = HERE.parents[1] / "output", 9999, "everybody"


def everybody(G, M, atlas):
    """`Made` for the genes without a main maker, in at least two organs."""
    genes = {t: next(g.genes[g.names.index(t)] for g in G.values() if t in g.names) for t in M.tissues}
    has = {}
    for t in M.tissues:
        s = atlas.common[t].reindex(genes[t])
        top = s.max(1)
        has[t] = pd.Series(1.0, index=genes[t][(top < .5).to_numpy()])
    w = pd.DataFrame(has).reindex(columns=M.tissues)
    n = w.notna().T.groupby(np.array(M.organ)).any().T.sum(1)
    E = SimpleNamespace(tissues=M.tissues, organ=M.organ, organs=M.organs, cells=[ALL], share={ALL: w[n >= 2]})
    E.table, E.by_organ = (lambda g, c, v: Q.Made.table(E, g, c, v)), (lambda names, u: Q.Made.by_organ(E, names, u))
    return E


def clock_genes(G, M):
    """Curves from the clock genes themselves: slope of each on the body's clock (animals: on the hour), as `squares` reads other genes."""
    col, names = [], list(Q.C.CLOCK.genes)
    for s, g in enumerate(G.values()):
        for i, t in enumerate(g.names):
            if isinstance(g, Q.Group):
                Y = g.P.t[i].Y
                y = Y.loc[:, ~Y.columns.duplicated()].reindex(columns=names).to_numpy(float)
                c = g.P.c[i]
                y, h = y - c.basis @ (c.basis.T @ np.nan_to_num(y)), g.P.h[i]
                q, noise = c.q.sum(), g.P.noise[i]
                raw = h.T @ h
                k = np.linalg.inv(raw - q * noise)
                b = k @ (h.T @ np.nan_to_num(y))
                v = np.maximum((np.nan_to_num(y) ** 2).sum(0) - np.einsum("ag,ab,bg->g", h.T @ np.nan_to_num(y), np.linalg.inv(raw), h.T @ np.nan_to_num(y)), 1e-9) / (q - 2)
                b2, e = np.sum(b**2, 0), v * np.trace(k @ raw @ k) / 2
            else:
                b, v, d, tr = g._fit(g.expr[i].reindex(columns=names).to_numpy(float), i, g.rows(i, None))
                b2, e = np.sum(b**2, 0), v * tr / 2
            ok = np.isfinite(b2) & (b2 > 0)
            col.append((s, g.organ[i], [np.where(ok, b2, np.nan), np.where(ok, e, np.nan)]))
    return Q.Sizes(M, G, col, lambda y, n, unit: Q.curves(y, n, unit))


def main():
    rows, size, whole = [], [], {}
    for j, data in enumerate(W.SETS):
        G, M = W.load(data)
        A = G["sudden"].P.atlas if data == "gtex" else G[data].atlas
        if data != "gtex":                                                             # expression of the clock genes, which `Timed` leaves out of its genes
            import animals as AN
            T = AN.tables(data)
            G[data].expr = [(y := T[t][0].y.rename(columns=AN.canonical)).loc[:, ~y.columns.duplicated()] for t in G[data].names]
        x, perm = Q.strengths(M, G), Q.exchanges(len(M.organs), N, S628.rng(30, j))
        E = everybody(G, M, A)
        sq = lambda g, i, k: g.squares(i, None, None)                                   # noqa: E731
        S = {"clock genes": clock_genes(G, M), "genes everybody makes": Q.sizes(E, G, ALL, sq)}
        cells = {c: Q.sizes(M, G, c, lambda g, i, k: g.squares(i, None, k)) for c in M.cells}
        hows = ["between", "change"] if data == "gtex" else ["between"]
        for name, s in S.items():
            for how in hows + (["both"] if len(hows) == 2 else []):
                b = [(x[h], [getattr(s, h)], Q.TAU[h]) for h in hows if how in (h, "both")]
                rows.append(S628.row(t := Q.Slope(b, perm), data=data, reading=how, what=name))
                whole[data, how, name] = t
            for how in hows:
                v = getattr(s, how)
                size += [dict(data=data, reading=how, what=name, organ=M.organs[o], log_strength=x[how][o], log_size=Q.U[np.argmax(v[o])]) for o in np.flatnonzero(np.isfinite(v).all(1))]
        for how in hows + (["both"] if len(hows) == 2 else []):
            b = [(x[h], [Q.contrast(getattr(S["genes everybody makes"], h), getattr(s, h)) for s in cells.values()], Q.TAU[h] * np.sqrt(2)) for h in hows if how in (h, "both")]
            rows.append(S628.row(t := Q.Slope(b, perm), data=data, reading=how, what="everybody's minus supporting cells'"))
            whole[data, how, "everybody's minus supporting cells'"] = t
        print(data, "genes everybody makes:", E.share[ALL].notna().sum().describe().round(0).to_dict(), flush=True)
    for what in ("clock genes", "genes everybody makes", "everybody's minus supporting cells'"):
        g, b, m = whole["gtex", "both", what], whole["baboon", "between", what], whole["mouse", "between", what]
        rows += [S628.row(b + m, data="animals", reading="between", what=what), S628.row(g + b + m, data="all three", reading="both", what=what)]
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "post_slopes.csv", index=False)
    pd.DataFrame(size).to_csv(OUT / "post_sizes.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(6)
    t0 = time.time()
    main()
    print(f"{time.time() - t0:.0f} s")
