"""A626: do the genes that a cell type makes go, inside that cell type, with the clock of the same donor's other cells, at the hours the bulk gives them?

    R = Reading(unit, bulk, kind)          genes made mainly by the unit's cell type (share >= .5 in the bulk tissue); r: their slopes in the bulk, shrunk
    R.T(h)                                 evidence: sum over genes of w r . b (w = 1 / variance); b: slope of the gene on h in the unit, donors weighted by V
    R.full                                 what T is on average if the genes keep the whole programme of the bulk per unit of h (cross-fitted between GTEx donors)
    R.kept(h)                              T / full, complex: angle = hours apart
    R.Qc, R.fullc                          the same with r freed of what level, length and GC content of the genes explain (`sequence.py`): a library that favours
                                           GC-rich or long genes, or a shift of all genes of the cell type, adds nothing ("own hours")

Genes of one donor move together (quality, state of the tissue). V is the inverse of the donors' covariance in genes that are NOT daily in the bulk, so a donor whose
genes are all shifted counts less. It never sees h, so the null (states exchanged between the donors of a stratum) stays exact.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import cells as S  # noqa: E402
import reference as R  # noqa: E402
import sequence as G  # noqa: E402
from common import gene_link as L  # noqa: E402

MAIN, RHO, LEAST = .5, 10.0, 10
FAMILY = {"mural cell": "smooth muscle", "pericyte": "smooth muscle", "smooth muscle": "smooth muscle", "keratinocyte": "stratified epithelium", "squamous epithelium": "stratified epithelium",
          "luminal epithelium": "breast epithelium", "basal epithelium": "breast epithelium", "alveolar type 1": "alveolar epithelium", "alveolar type 2": "alveolar epithelium",
          "excitatory neuron": "neuron of the cortex", "inhibitory neuron": "neuron of the cortex"}
SUPPORT = ["endothelium", "fibroblast", "macrophage", "smooth muscle"]
family = lambda c: FAMILY.get(c, c)                                                    # noqa: E731


def off(b, V):
    return b - (b @ V.T) @ V if len(V) else b


class Reading:
    def __init__(self, u: S.Unit, B: R.Bulk, kind="body", cell=None, low=MAIN, high=1.01, rho=RHO):
        """`cell`: whose genes (default the unit's own); genes with a share in [low, high)."""
        self.u, self.cell, self.kind = u, cell or u.cell, kind
        ref, share = B.slopes(u.organ, kind), B.share(u.organ)
        p = share[self.cell].reindex(u.genes) if self.cell in share else pd.Series(np.nan, index=u.genes)
        q = ref.reindex(u.genes)
        r = R.shrink(q[["re", "im"]].fillna(0).to_numpy().T, q["var"].fillna(np.inf).to_numpy())
        self.j = np.flatnonzero((p >= low).to_numpy() & (p < high).to_numpy() & q["var"].notna().to_numpy())
        self.genes = u.genes[self.j]
        axes = u.c.loadings(u.genes)                                                   # the unit was read without its main axes: neither has them the reference
        self.r, self.w = off(r, axes)[:, self.j], 1 / u.var[self.j]
        still = np.flatnonzero(np.sum(r**2, 0) == 0)
        z = u.y[:, still] / np.sqrt(np.maximum(u.var[still], 1e-9))
        n = len(u.donor)
        K = z @ z.T / max(len(still), 1)
        B0 = u.c.basis
        self.V = np.linalg.inv(np.eye(n) + rho * K)
        self.V = self.V * (n - B0.shape[1]) / np.trace(self.V - B0 @ (B0.T @ self.V))
        self.tr = float(np.trace(self.V - B0 @ (B0.T @ self.V)))
        X = L.basis(G.design(self.genes, u.level.reindex(self.genes)) * np.sqrt(self.w)[:, None]) if len(self.j) else np.zeros((0, 1))
        own = lambda x: x - (x * np.sqrt(self.w) @ X) @ X.T / np.sqrt(self.w)          # noqa: E731  weighted residual
        self.Q, self.Qc = (self.V @ (u.y[:, self.j] @ (self.w * x).T) for x in (self.r, own(self.r)))            # donors x 2
        full, fullc, parts = 0.0, 0.0, 0.0
        for g, rf, bf, tie, part in B.halves(u.organ, kind):
            at = g.get_indexer(u.genes)
            ok = at >= 0
            a, b, t = np.zeros((2, len(at))), np.zeros((2, len(at))), np.zeros(len(at))
            a[:, ok], b[:, ok], t[ok] = rf[:, at[ok]], bf[:, at[ok]], (tie[0, 0] + tie[1, 1])[at[ok]]
            a, b = off(a, axes)[:, self.j], off(b, axes)[:, self.j]
            full += float(np.sum(self.w * (np.sum(a * b, 0) - t[self.j])))
            fullc += float(np.sum(self.w * (np.sum(own(a) * b, 0) - t[self.j])))
            parts += part
        self.full, self.fullc = full / parts, fullc / parts

    def S(self, h):
        """Weighted sum of squares of the state without the error of its reading."""
        raw = h.T @ self.V @ h
        e, w = np.linalg.eigh(raw - self.tr * self.u.noise)
        return (w * np.maximum(e, .05 * np.trace(raw))) @ w.T

    def moment(self, h, Q=None):
        """2 x 2: sum over genes of (slope b) (w r)'."""
        return np.linalg.solve(self.S(h), h.T @ (self.Q if Q is None else Q))

    def T(self, h, Q=None):
        return float(np.trace(self.moment(h, Q)))

    def kept(self, h):
        M = self.moment(h)
        return complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / self.full


def readings(units, B, kind="body", least=LEAST, **k):
    """All units whose organ is in the bulk reference and that make at least `least` genes."""
    out = []
    for u in units:
        if u.organ in B.organs and (k.get("cell") or u.cell) in B.share(u.organ):
            r = Reading(u, B, kind, **k)
            if len(r.j) >= least:
                out.append(r)
    return out


def states(units, rng=None):
    """Clean states of all units: as read (rng None) or exchanged between the donors of a stratum. One random key per donor: all cell types of a donor, and all
    organs of a donor measured in several, go together."""
    if rng is None:
        return [u.c.h[0] for u in units]
    key = {d: rng.random() for d in sorted({d for u in units for d in u.donor})}
    return [u.c.project(u.raw[u.order(key)]) for u in units]


class Pool:
    """Units of one kind of cell read together, weight = expected evidence / its variance under the null (known before any real state is read)."""

    def __init__(self, V, null, by=lambda v: family(v.cell)):
        """`null`: draws x readings, T of exchanged states."""
        self.V, self.sets = V, {}
        for n, v in enumerate(V):
            self.sets.setdefault(by(v), []).append(n)
        full = np.array([v.full for v in V])
        self.sd = null.std(0)
        self.full, self.a = full, np.maximum(full, 0) / self.sd**2
        self.null = self.z(null)

    def z(self, T):
        """(...) x sets: standardised evidence."""
        T = np.atleast_2d(T)
        return np.stack([(T[:, i] * self.a[i]).sum(1) / max(np.sqrt((self.a[i] ** 2 * self.sd[i] ** 2).sum()), 1e-12) for i in self.sets.values()], 1)

    def expected(self):
        """Standardised evidence if the whole programme of the bulk is kept, per unit of the state as read."""
        return self.z(self.full[None])[0]

    def kept(self, k):
        """Share kept per set, k: kept of every reading."""
        return np.array([(self.a[i] * self.full[i] * k[i]).sum() / max((self.a[i] * self.full[i]).sum(), 1e-12) for i in self.sets.values()])

    def p(self, T):
        return (1 + (self.null >= self.z(T)).sum(0)) / (len(self.null) + 1)


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.maximum.accumulate((len(p) - np.arange(len(p))) * p[o])
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out
