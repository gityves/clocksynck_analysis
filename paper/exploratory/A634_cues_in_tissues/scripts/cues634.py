"""A634: do the top binding targets of a cue's factor go with the body's clock in whole tissue (GTEx, sudden deaths)? Everything is linear in the slopes, so exchanged
donors, exchanged genes and planted cues are matrix products.

    S = Setup()                       tissues, cue genes in, clock and clock-like genes out; weights of every reading; patterns; noise with donors exchanged
    m, G = S.read(states)             readings tissues x readings (complex) and slopes of all genes, from states of the donors (list, one n x 2 array per tissue)
    S.test(m, G, rng)                 per pattern and reading: size, noise, p

Reading: mean slope of a factor's TOP targets among the genes the tissue expresses, against all its other genes, weighted by precision.
Patterns: everywhere (mean over organs, weighted by precision), organ (one organ against the mean of the others).
Noise of a reading = donors (states exchanged as wholes) + genes (slopes exchanged between genes of like level, breadth and binding in general), less the part of the gene noise
that is already in the donors' (gene exchange with donors exchanged).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A633_drivers_in_cells/scripts")]
import drivers633 as D  # noqa: E402  sets the paths
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import norm  # noqa: E402

import bulk632 as M  # noqa: E402
import daily as Y  # noqa: E402
import maps628 as MP  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common import tf_activity as F  # noqa: E402

OUT, TOPS = HERE.parents[1] / "output", (100, 200, 500)
FIVE = {"cortisol": "NR3C1", "heat": "HSF1", "low oxygen": "HIF1A", "cholesterol, feeding": "SREBF1", "physical activity": "SRF"}
CLOCK_F = ("ARNTL", "CRY1", "HLF", "TEF")                                              # the four that A613 found


class Setup:
    def __init__(self, group="sudden", nulls=1000, seed=634):
        B = F.binding("hg38")
        B = B[~B.index.isin(D.CLOCK_OUT)]
        old, Y.C.EXCLUDED = Y.C.EXCLUDED, D.CLOCK_OUT                                  # cue genes stay in
        try:
            A = MP.atlas()
            Y.MAP_ORGAN.update({t: o for o, d in Y.AT.ORGANS.items() for t in d["gtex"]})
            T = [t for t in M.X.organs(M.X.meta(), group, least=50, hours=True) if t.info["tissue"] in A.share]
            self.P = P = Y.Panel(T, A)
        finally:
            Y.C.EXCLUDED = old
        self.t, self.c, self.names, self.organ = P.t, P.c, P.names, np.array(P.organ)
        self.genes = P.all.intersection(B.index)
        self.B = B.loc[self.genes].to_numpy(float)
        self.factors, self.lists = list(B.columns), D.lists()
        self.readings = [f"top{k} {f}" for k in TOPS for f in self.factors] + ["list " + k for k in self.lists]
        self.at, self.J, self.W, self.yW, self.load = [], [], [], [], []
        level = np.full((len(P.t), len(self.genes)), np.nan)
        for i, c in enumerate(P.c):
            at = c.genes.get_indexer(self.genes)
            J = np.flatnonzero(at >= 0)
            y = c.y[:, at[J]].astype(float)
            m = P.t[i].Y
            m = pd.Series(m.to_numpy(float).mean(0), index=[Y.canonical(g) for g in m.columns])
            level[i, J] = m[~m.index.duplicated()].reindex(self.genes[J])
            W = np.zeros((len(self.genes), len(self.readings)))
            W[J] = self.weights(J, y.var(0))
            self.at.append(at), self.J.append(J), self.W.append(W), self.yW.append(y @ W[J])
            self.load.append(c.axes[:, at[J]])
        self.WJ = [w[j].astype(np.float32) for w, j in zip(self.W, self.J)]
        self.breadth = np.isfinite(level).sum(0)
        q = lambda v, n: pd.qcut(pd.Series(v).rank(method="first"), n, labels=False).to_numpy()  # noqa: E731
        lev = np.nanmean(level, 0)
        self.pool = (np.digitize(self.breadth, [len(P.t) // 2, len(P.t)]) * 100 + q(lev, 5) * 10 + q(self.B.mean(1), 5))
        self.pools = [np.flatnonzero(self.pool == v) for v in np.unique(self.pool)]
        rng = np.random.default_rng(seed)
        ex = [M.Q.W.exchange(self.t, rng) for _ in range(nulls)]
        null = np.stack([self.read([x[1] for x in e], genes=False)[0] for e in ex])
        self.patterns(null)
        self.donors = np.stack([np.mean(np.abs(np.einsum("t,ntf->nf", k, null)) ** 2, 0) for k in self.K])   # patterns x readings
        by_hour = np.stack([self.read([x[2] for x in e], genes=False, exact=True)[0] for e in ex])
        self.hours = np.stack([np.mean(np.abs(np.einsum("t,ntf->nf", k, by_hour)) ** 2, 0) for k in self.K])
        c = np.mean([self.frame(i) for i in range(len(self.names))])
        self.turn = c / abs(c)
        both = []
        for _ in range(10):                                                            # gene noise that comes from the donors
            both.append(self.by_genes(self.read([x[1] for x in M.Q.W.exchange(self.t, rng)])[1], rng, 50))
        self.shared = np.mean(both, 0)

    def weights(self, J, v):
        w = 1 / np.maximum(v, np.quantile(v, .2))
        s, cols = self.B[J], []
        o = np.argsort(-s, 0)
        for k in TOPS:
            q = np.zeros(s.shape)
            np.put_along_axis(q, o[:k], 1, 0)
            cols.append(q)
        q = np.c_[np.hstack(cols), np.stack([self.genes[J].isin(g) for g in self.lists.values()], 1)] * w[:, None]
        some = (q > 0).sum(0) >= 5
        q = np.where(some, q / np.maximum(q.sum(0), 1e-12) - (w / w.sum())[:, None], 0)
        return q

    def patterns(self, null):
        """K: patterns x tissues. Weight of an organ: precision of the mean of its tissues with donors exchanged."""
        organs, big = sorted(set(self.organ)), null[:, :, [n.startswith("top200") for n in self.readings]]
        O = np.stack([(self.organ == o) / np.sum(self.organ == o) for o in organs])
        p = 1 / np.array([np.median(np.mean(np.abs(np.einsum("t,ntf->nf", o, big)) ** 2, 0)) for o in O])
        K = [p @ O / p.sum()]
        for i in range(len(organs)):
            q = np.where(np.arange(len(organs)) == i, 0, p)
            K.append(O[i] - q @ O / q.sum())
        self.organs, self.K, self.where, self.precision = organs, np.stack(K), ["everywhere"] + ["organ: " + o for o in organs], p / p.sum()

    # ---- slopes ---------------------------------------------------------------------------------------------------------------------------

    def ops(self, i, state, exact=False):
        """2 x donors: takes a cleaned expression to its slope on the state, the error of the state's reading taken out."""
        c = self.c[i]
        h = c.project(state)
        hh = h.T @ h
        S = hh - (0 if exact else c.q.sum() * c.noise[0])
        e, w = np.linalg.eigh(S)
        return ((w / np.maximum(e, .05 * np.trace(hh))) @ w.T) @ h.T

    def read(self, states, genes=True, exact=False, plus=None):
        """plus: planted, list of (true state, 2 x genes)."""
        m, G = [], []
        for i, s in enumerate(states):
            a = self.ops(i, s, exact)
            z = a @ self.yW[i]
            b = None
            if plus is not None:
                b = (a @ self.c[i].project(plus[i][0])) @ self.off(i, plus[i][1])
                z = z + b @ self.W[i][self.J[i]]
            m.append(z[0] + 1j * z[1])
            if genes:
                g = np.zeros(len(self.genes), complex)
                q = a @ self.c[i].y[:, self.at[i][self.J[i]]] + (0 if b is None else b)
                g[self.J[i]] = q[0] + 1j * q[1]
                G.append(g)
        return np.stack(m), np.stack(G) if genes else None

    def off(self, i, b):
        """Planted slopes without what the main axes take out."""
        b, load = b[:, self.J[i]], self.load[i]
        return b - (b @ load.T) @ load

    def by_genes(self, G, rng, n):
        """Mean square of every pattern and reading with the slopes of the genes exchanged (one exchange for all tissues; a gene not measured in a tissue takes no part)."""
        tot = np.zeros((len(self.K), len(self.readings)))
        G2 = np.stack([G.real, G.imag], 1).astype(np.float32)
        for _ in range(n):
            to = np.arange(len(self.genes))
            for j in self.pools:
                to[j] = rng.permutation(j)
            m = []
            for i, J in enumerate(self.J):
                g = G2[i][:, to[J]]
                z = g @ self.WJ[i] / np.sqrt(max(np.mean(g[0] != 0), .2))
                m.append(z[0] + 1j * z[1])
            tot += np.abs(self.K @ np.stack(m)) ** 2
        return tot / n

    def test(self, m, G, rng, n=200):
        r = self.K @ m
        noise = self.donors + np.maximum(self.by_genes(G, rng, n) - self.shared, 0)
        z = np.abs(r) ** 2 / np.maximum(noise, 1e-30)
        return r, noise, np.exp(-z)

    def hour(self, r, mh):
        """One-sided p that readings by the recorded hour (tissues x readings) point the way of `r`; donors exchanged."""
        along = (np.conj(self.K @ mh * self.turn) * r).real / np.maximum(np.abs(r), 1e-30)
        return norm.sf(along / np.sqrt(np.maximum(self.hours, 1e-30) / 2))

    def frame(self, i):
        """Complex c in: state = c e^iwt + rest (recorded hour)."""
        h, u = (v[:, 0] + 1j * v[:, 1] for v in (self.c[i].h[0], self.c[i].h[1]))
        return np.vdot(u, h) / np.vdot(u, u).real


def table(S, r, noise, p, **info):
    a, b = np.meshgrid(np.arange(len(S.where)), np.arange(len(S.readings)), indexing="ij")
    return pd.DataFrame(dict(pattern=np.array(S.where)[a.ravel()], reading=np.array(S.readings)[b.ravel()], size=np.abs(r).ravel(), angle=np.angle(r).ravel(), noise=np.sqrt(noise).ravel(), p=p.ravel())).assign(**info)
