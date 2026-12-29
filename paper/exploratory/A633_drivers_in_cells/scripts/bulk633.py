"""A633, whole tissue (GTEx, sudden deaths): the same activities from slopes on the body's clock (other organs of the donor), cue genes in.

    G = Tissues(S)           readings of `drivers633.Setup` per tissue: all genes ("everywhere"), or genes weighted by the share a supporting cell type makes of them
    G.mean(slopes, p)        mean over organs of a pattern, complex, one number per reading
    G.agree(p, z)            for a complex number z per reading from the cells: how far the tissues point the same way, p from donors exchanged and genes exchanged (one-sided)
"""
import drivers633 as D  # sets the paths
import numpy as np
import pandas as pd

import bulk632 as M
import daily as Y
import maps628 as MP


class Tissues:
    def __init__(self, S):
        self.S = S
        old, Y.C.EXCLUDED = Y.C.EXCLUDED, D.CLOCK_OUT                                  # cue genes stay in, as in the cells
        try:
            A = MP.atlas()
            Y.MAP_ORGAN.update({t: o for o, d in Y.AT.ORGANS.items() for t in d["gtex"]})
            T = [t for t in M.X.organs(M.X.meta(), "sudden", least=50, hours=True) if t.info["tissue"] in A.share]
            self.P = P = Y.Panel(T, A, amounts=True)
        finally:
            Y.C.EXCLUDED = old
        self.organ, self.at, self.W, self.v = [Y.MAP_ORGAN[t] for t in P.names], [], [], []
        for i, t in enumerate(P.names):
            at = S.genes.get_indexer(P.genes[i])
            v = (P.y[i].astype(float) ** 2).mean(0)
            share = A.common[t].reindex(P.genes[i])
            sets = {"everywhere": np.ones(len(at))} | {"cell type: " + f: share[f].fillna(0).to_numpy() ** 2 if f in share else np.zeros(len(at)) for f in D.SUPPORT}
            self.at.append(at), self.v.append(v)
            self.W.append({p: self.weights(at, v, q) for p, q in sets.items() if np.sum(q[at >= 0]) >= 30})

    def weights(self, at, v, q):
        J = np.flatnonzero((at >= 0) & (v > 1e-8) & (q > .01))
        w = q[J] / np.maximum(v[J], np.quantile(v[J], .2))
        w = w / w.mean()
        X = self.S.B[at[J]]
        X = (X - np.average(X, axis=0, weights=w)) / np.maximum(X.std(0), 1e-9)
        r = np.sqrt(w)
        U, d, Vt = np.linalg.svd(X * r[:, None], full_matrices=False)
        lam = .3 * np.sum(d**2) / len(d)                                               # fixed in advance: a third of the mean strength of a factor
        W = (U * (d / (d**2 + lam))) @ Vt * r[:, None]
        G, cols = self.S.genes[at[J]], []
        for g in self.S.lists.values():
            k = G.isin(g) * w
            cols.append(k / k.sum() if np.sum(k > 0) >= 5 else np.full(len(J), np.nan))
        W = np.c_[W, np.stack(cols, 1)]
        W = W - np.outer(w / w.sum(), W.sum(0))
        return J, W / np.sqrt(np.sum(W**2 / w[:, None], 0))

    def slopes(self, to=None):
        """{pattern: tissues x readings, complex}; `to`: genes exchanged."""
        P, n, out = self.P, len(self.S.genes), {}
        for i in range(len(P.names)):
            b = P.beta(i)[0]
            if to is not None:
                full = np.zeros((2, n))
                ok = self.at[i] >= 0
                full[:, self.at[i][ok]] = b[:, ok]
                b = np.where(ok, full[:, to][:, np.maximum(self.at[i], 0)], 0)
            for p, (J, W) in self.W[i].items():
                x = b[:, J] @ W
                out.setdefault(p, {})[i] = x[0] + 1j * x[1]
        return out

    def mean(self, s, p):
        t = pd.DataFrame(s[p]).T.groupby(lambda i: self.organ[i]).mean()               # tissues of an organ first
        if p != "everywhere":                                                          # a cell type against the whole tissue of the same organs
            a = pd.DataFrame({i: s["everywhere"][i] for i in s[p]}).T.groupby(lambda i: self.organ[i]).mean()
            t = t - a
        return np.nanmean(t.to_numpy(), 0)

    def agree(self, p, z, rng, n=999):
        P, way = self.P, np.conj(z / np.abs(z))
        P.set()
        now = (way * self.mean(self.slopes(), p)).real
        genes = np.stack([(way * self.mean(self.slopes(self.S.exchange(rng)), p)).real for _ in range(n)])
        donors = []
        for _ in range(n):
            P.set([x[1] for x in M.Q.W.exchange(P.t, rng)])
            donors.append((way * self.mean(self.slopes(), p)).real)
        P.set()
        donors = np.stack(donors)
        return now, (1 + (genes >= now).sum(0)) / (n + 1), (1 + (donors >= now).sum(0)) / (n + 1)
