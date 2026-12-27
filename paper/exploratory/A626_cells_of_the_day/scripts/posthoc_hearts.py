"""A626, post hoc on the timed hearts: does the morning - afternoon difference point to the hours at which the hearts were taken, and how many single genes go the way
the bulk predicts?

    python posthoc_hearts.py         # ../output/{posthoc_hearts_hours,posthoc_hearts_genes}.csv

Hours: the difference between two times of the day eight hours apart, centred at c (12:00 as recorded), is predicted from sudden deaths for every c; the best c, and its spread when patients are
exchanged, say where in the day the difference points. Genes: of the genes a cell type makes, those clearest in the bulk (chi-square of the link with the clock, sudden deaths).
"""
import itertools
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import reference as R  # noqa: E402
import timed as H  # noqa: E402
from common import clock_outputs as C14  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"


def exchanges(lab):
    i, j = np.flatnonzero(lab == 0), np.flatnonzero(lab == 1)
    out = []
    for x in itertools.combinations(i, len(i) // 2):
        for y in itertools.combinations(j, len(j) // 2):
            e = np.full(len(lab), -.5)
            e[[*x, *y]] = .5
            out.append(e)
    return np.array(out)


def points(rows, t, t0, centre, what, name):
    """The hour at which the evidence of the difference is largest, and its spread when patients are exchanged."""
    turn = np.exp(2j * np.pi * centre / 24)
    z, z0 = (t * turn).sum(), (t0 * turn).sum(1)
    off = np.exp(-1j * np.angle(z))
    rows.append(dict(what=what, cell=name, value=(np.angle(z) * 12 / np.pi) % 24, se=float((z0 * off).imag.std() / abs(z) * 12 / np.pi), z=abs(z) / (z0 * off).real.std(), p=float((np.abs(z0) >= abs(z) - 1e-12).mean())))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(6)
    pd.set_option("display.width", 220)
    B = R.Bulk()
    who, rows, genes = H.hours(), [], []
    for kind in ("body", "hour"):
        C = H.load(B, kind)
        w = who.loc[C[0].donor]
        lab, d = w.apnoea.to_numpy(int), np.where(w.morning, .5, -.5)
        D = exchanges(lab)
        centre = np.arange(0, 24, .5)
        T, T0, full, sd = [], [], [], []
        for c in C:
            c.set(lab)
            ref = B.slopes("heart", kind).reindex(c.genes)
            r = R.shrink(ref[["re", "im"]].to_numpy().T, ref["var"].to_numpy())
            E = np.array([B.at_hour("heart", x - 4) - B.at_hour("heart", x + 4) for x in centre])          # centres x 2
            Q = c.V @ (c.y @ (c.w * (E @ r)).T)                                        # patients x centres
            norm = lambda e: np.einsum("ni,ij,nj->n", e, c.V, e)                       # noqa: E731
            dd, D1 = c.clean(d)[None], D - (D @ c.B0) @ c.B0.T
            t, t0 = (dd @ Q / norm(dd)[:, None])[0], D1 @ Q / norm(D1)[:, None]
            at = np.flatnonzero(centre == 12)[0]
            T.append(t), T0.append(t0), full.append(c.full), sd.append(t0[:, at].std())
            pair = np.array([np.sum(d[lab == s] * 1) for s in (0, 1)])
            assert np.allclose(pair, 0)
            if kind == "body":
                b = c.genes_table(d)
                size = np.sum(r**2, 0) / ref["var"].to_numpy()                          # clear in the bulk
                genes.append(b.assign(clear=size, chi=np.sum(ref[["re", "im"]].to_numpy() ** 2, 1) / ref["var"].to_numpy()))
                y = c.y
                for n in (25, 50, 100, 200, 400):
                    k = np.argsort(-b.assign(x=genes[-1].chi).x.to_numpy())[:n]
                    k = k[np.abs(c.p[k]) > 0]
                    if len(k) < min(n, len(c.j)) * .5 or n > len(c.j):
                        continue
                    same = lambda e: np.mean(np.sign((c.clean(e) @ c.V @ y[:, k])) == np.sign(c.p[k]))                                   # noqa: E731
                    s, s0 = same(d), np.array([same(e) for e in D])
                    rows.append(dict(what="same direction", cell=c.cell, n=len(k), value=s, expected=s0.mean(), p=float((s0 >= s - 1e-12).mean())))
        a = np.maximum(full, 0) / np.array(sd) ** 2
        sets = {c.cell: np.eye(len(C))[n] for n, c in enumerate(C)} | {"all cells": a}
        for name, v in sets.items():
            t, t0 = np.einsum("c,cx->x", v, np.array(T)), np.einsum("c,cnx->nx", v, np.array(T0))
            points(rows, t, t0, centre, f"hour at the middle, reference {kind}", name)
        if kind == "body":                                                             # the same for the clock genes (reference: recorded hour)
            b14, u, T, T0 = H.clock_slopes(B), lambda h: np.array([np.cos(h * C14.W24), np.sin(h * C14.W24)]), [], []
            for c in C:
                g = [x for x in b14.columns if x in c.E.y.columns and c.E.counts[x] >= 3]
                y = c.E.y[g].to_numpy(float)
                y = y - c.B0 @ (c.B0.T @ y)
                v = np.maximum((y**2).sum(0) / (len(y) - c.B0.shape[1]), 1e-9)
                Q = c.V @ (y @ (np.array([(u(x - 4) - u(x + 4)) @ b14[g].to_numpy() for x in centre]) / np.maximum(v, np.quantile(v, .25))).T)
                dd, D1 = c.clean(d)[None], D - (D @ c.B0) @ c.B0.T
                T.append((dd @ Q / norm(dd)[:, None])[0]), T0.append(D1 @ Q / norm(D1)[:, None])
                points(rows, T[-1], T0[-1], centre, "hour at the middle, clock genes", c.cell)
            v = np.array([1 / x[:, at].std() for x in T0])
            points(rows, np.einsum("c,cx->x", v, np.array(T)), np.einsum("c,cnx->nx", v, np.array(T0)), centre, "hour at the middle, clock genes", "all cells")
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "posthoc_hearts_hours.csv", index=False)
    print(t.round(3).to_string())
    g = pd.concat(genes)
    g.to_csv(OUT / "posthoc_hearts_genes.csv", index=False)
    g["same"] = np.sign(g.found) == np.sign(g.predicted)
    for c in ("cardiomyocyte", "fibroblast", "endothelium"):
        q = g[(g.cell == c) & g.same].assign(s=lambda x: x.t.abs() * np.sqrt(x.chi)).sort_values("s", ascending=False).head(14)
        print(c, ", ".join(f"{r.gene} ({r.found:+.2f}, predicted {r.predicted:+.2f}, t {r.t:.1f})" for r in q.itertuples()))
