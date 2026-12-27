"""A627: how much of their day do the genes of each cell type keep in intensive care? Bulk tissue of GTEx, genes sorted by the cell type that makes them (A624).

    C = Care(sudden, other)                two panels (`daily.Panel`, amounts of the cell types taken out) of the same tissues, different donors
    C.sums(states...)                      per tissue and cell type: N (what the other donors show) and D (what sudden deaths show), complex
    kept = N / D                           1: the same change per unit of the body's clock; angle: hours apart

The programme r of a tissue is learned in four fifths of the sudden deaths (slopes shrunk by their noise); D reads it in the last fifth, N in the other donors:
no person meets itself (what the shared covariates add to D is taken off, `Panel.split`), and without a link N = 0 on average. Every tissue is read without its main axes of expression; as these hold a part of the programme, not the
same in both groups, both sides are read without the axes of both.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A624_makers/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import daily as D  # noqa: E402

MAIN = .5
NAME = {**D.ONE_NAME, "luminal epithelium": "breast epithelium", "basal epithelium": "breast epithelium", "alveolar type 1": "alveolar epithelium", "alveolar type 2": "alveolar epithelium"}
SUPPORT = ["endothelium", "fibroblast", "macrophage", "smooth muscle"]
MUSCULAR = {"artery", "gut wall"}                                                      # organs whose working cell is the smooth muscle


def role(organ, cell):
    """working cell of the organ, supporting cell, or neither (blood cells, rare cells)."""
    if cell in SUPPORT:
        return "working" if cell == "smooth muscle" and organ in MUSCULAR else "supporting"
    return "working" if cell in WORKING.get(organ, ()) else "other"


WORKING = {"liver": ["hepatocyte"], "heart": ["cardiomyocyte"], "muscle": ["muscle fibre"], "lung": ["alveolar epithelium", "airway epithelium"], "thyroid": ["thyrocyte"], "subcutaneous fat": ["adipocyte"],
           "visceral fat": ["adipocyte"], "breast": ["breast epithelium", "adipocyte"], "skin": ["stratified epithelium"], "gullet mucosa": ["stratified epithelium"], "prostate": ["luminal epithelium", "breast epithelium", "basal epithelium"]}


def spread(hh, noise):
    """Sum of squares of the state without the error of its reading."""
    e, w = np.linalg.eigh(hh - noise)
    return (w * np.maximum(e, .05 * np.trace(hh))) @ w.T


class Care:
    def __init__(self, sudden: D.Panel, other: D.Panel, low=MAIN):
        self.a, self.b = sudden, other
        self.tissues = [t for t in sudden.names if t in other.names]
        self.i, self.j = [sudden.names.index(t) for t in self.tissues], [other.names.index(t) for t in self.tissues]
        self.organ = [D.MAP_ORGAN[t] for t in self.tissues]
        self.parts, self.rows = [], []
        for n, t in enumerate(self.tissues):
            ga, gb = sudden.genes[self.i[n]], other.genes[self.j[n]]
            g = ga.intersection(gb)
            ca, cb = sudden.c[self.i[n]], other.c[self.j[n]]
            s = sudden.atlas.share[t].reindex(g).fillna(0)
            s = s.T.groupby(lambda c: NAME.get(c, c)).sum().T
            sets = {k: np.flatnonzero((s[k] >= low).to_numpy()) for k in s}
            sets["several"] = np.flatnonzero(((s.max(1) < low) & (s.max(1) > 0)).to_numpy())
            for k, at in sets.items():
                if len(at) >= 10:
                    self.rows.append((n, k, at))
            self.parts.append((ga.get_indexer(g), gb.get_indexer(g), ca.loadings(g), cb.loadings(g)))
        self.table = pd.DataFrame([dict(tissue=self.tissues[n], organ=self.organ[n], cell=k, genes=len(at), role=role(self.organ[n], k) if k != "several" else "several") for n, k, at in self.rows])

    @staticmethod
    def off(b, V):
        """Slopes (2 x genes) without what lies along loadings V (axes x genes)."""
        return b - (b @ V.T) @ V if len(V) else b

    def tissue(self, n, without=None):
        """(num, den) of every row of tissue n; `without`: group of persons left out on both sides."""
        P, Q, i, j = self.a, self.b, self.i[n], self.j[n]
        at, bt, Va, Vb = self.parts[n]
        use = Q.cells(None, without)
        sb = spread(Q.hh[j][use].sum(0), Q.q[j][use].sum() * Q.noise[j])
        bb = self.off(np.linalg.solve(sb, Q.hy[j][use][:, :, bt].astype(float).sum(0)), Va)
        rows = [(m, g) for m, (x, _, g) in enumerate(self.rows) if x == n]
        N, De = np.zeros(len(rows), complex), np.zeros(len(rows), complex)
        for f in range(P.n_folds):
            b, noise, bs, v, M, part = P.split(i, f, without)
            r, tie = D.shrink(b[:, at], noise[at], M)
            r, bs = self.off(r, Vb) / v[at], self.off(bs[:, at], Vb)
            for x, (_, g) in enumerate(rows):
                N[x] += part * self.product(r[:, g], bb[:, g])
                De[x] += self.product(r[:, g], bs[:, g]) - tie[g].sum()
        return [m for m, _ in rows], N, De

    @staticmethod
    def product(r, b):
        """sum over genes of conj(r) b, as complex numbers."""
        return complex(np.sum(r * b), np.sum(r[0] * b[1] - r[1] * b[0]))

    def sums(self, groups=True):
        """N and D: (1 + groups of persons left out) x rows; first line: everybody."""
        G = [None, *range(self.a.n_groups)] if groups else [None]
        N, De = np.zeros((len(G), len(self.rows)), complex), np.zeros((len(G), len(self.rows)), complex)
        for x, w in enumerate(G):
            for n in range(len(self.tissues)):
                m, a, b = self.tissue(n, w)
                N[x, m], De[x, m] = a, b
        return N, De


def jack(v):
    """(estimate, its standard error) from values with groups of persons left out (first line: everybody); complex values: error of the real part."""
    x, n = np.real(v[1:]), len(v) - 1
    return v[0], np.sqrt((n - 1) / n * np.sum((x - x.mean(0)) ** 2, 0))


def pool(table, N, De, by, rows=None):
    """Kept share per value of `by` (rows of tissues summed)."""
    out = []
    ok = np.ones(len(table), bool) if rows is None else rows
    for k, at in table[ok].groupby(by).indices.items():
        at = np.flatnonzero(ok)[at]
        e, s = jack(N[:, at].sum(1) / De[:, at].sum(1).real)
        z, sd = jack(De[:, at].sum(1).real)
        out.append((dict(zip(by, k)) if isinstance(by, list) else {by: k}) | dict(kept=e.real, se=s, hours=float(np.angle(e) * 12 / np.pi), sudden_z=float(z / sd), tissues=table.tissue.iloc[at].nunique(), genes=int(table.genes.iloc[at].sum())))
    return pd.DataFrame(out)


def contrast(table, N, De, a="supporting", b="working", whole=(1.0, 1.0)):
    """Share kept by the genes of supporting cells minus that of working cells, with the same balance of tissues on both sides: in every tissue both sides count
    with the smaller of their two D (fixed; tissues where one side is not read count nothing). Also the two shares, and the weight of every tissue.
    `whole`: what a programme kept in full reads on either side; the shares are divided by it."""
    role, x, y, names, w = table.role.to_numpy(), [], [], [], []
    for t, at in table.groupby("tissue").indices.items():
        s, k = at[role[at] == a], at[role[at] == b]
        if len(s) and len(k):
            ds, dk = De[0, s].sum().real, De[0, k].sum().real
            m = max(min(ds, dk), 0)
            names.append(t), w.append(m)
            x.append((N[:, s].sum(1).real * m / ds, De[:, s].sum(1).real * m / ds) if m else (0 * N[:, 0].real,) * 2)
            y.append((N[:, k].sum(1).real * m / dk, De[:, k].sum(1).real * m / dk) if m else (0 * N[:, 0].real,) * 2)
    p, q = (sum(v[0] for v in z) / sum(v[1] for v in z) / c for z, c in zip((x, y), whole))
    (e, s), (ep, sp), (eq, sq) = jack(p - q), jack(p), jack(q)
    return {"difference": float(e), "se": float(s), a: float(ep), f"{a}_se": float(sp), b: float(eq), f"{b}_se": float(sq)}, pd.DataFrame(dict(tissue=names, weight=np.array(w) / sum(w)))
