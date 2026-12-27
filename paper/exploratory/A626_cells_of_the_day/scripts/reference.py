"""A626: what the bulk says about every gene of an organ, from sudden deaths of GTEx: slope on the body's clock (read in the donor's other organs) and on the
recorded hour of death (memory only), amounts of the cell types taken out, and who makes the gene (A624).

    B = Bulk()
    B.slopes(organ, kind)             genes x (slope 2, its noise): inverse-variance mean over the organ's tissues; kind: "body" or "hour"
    B.halves(organ, kind)             per fold of the donors: slopes learned without it (shrunk), slopes in it, what shared covariates add to their product
    B.at_hour(organ, hour)            clock state of the organ at an hour of the day
    B.share(organ)                    genes x cell types: share of the gene's mRNA (mean over the organ's tissues)
Slopes are in the frame and unit of the organ's own clock state, as the single cells are read.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A624_makers/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
import daily as D  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

shrink = D.shrink


class Bulk:
    def __init__(self, group="sudden", least=50, atlas=None, meta=None, without=()):
        """`without`: donors left out (those whose single nuclei are read)."""
        self.meta = X.meta() if meta is None else meta
        m = self.meta[~self.meta.donor.isin(list(without))]
        self.A = atlas or D.Atlas()
        T = [t for t in X.organs(m, group, least=least, hours=True) if t.info["tissue"] in self.A.share]
        self.P = P = D.Panel(T, self.A, amounts=True)
        self.organ = [D.MAP_ORGAN[t] for t in P.names]
        self.organs = sorted(set(self.organ))
        own = {o: sum(t.info["own"] for t, q in zip(P.t, self.organ) if q == o) for o in self.organs}
        self.ahead = {o: float(np.angle(z)) if z else 0.0 for o, z in own.items()}     # how far the organ's own clock runs ahead of the body's
        # hour of the day -> clock state of the body: h = a exp(i w t), a from all donors (one number for all organs)
        num = den = 0.0
        for t in P.t:
            z, u = t.states[0][0], t.states[1][0]
            B = L.basis(np.c_[np.ones(len(z)), t.design])
            z, u = z - B @ (B.T @ z), u - B @ (B.T @ u)
            num, den = num + np.vdot(u, z), den + np.vdot(u, u).real
        self.a = complex(num / den)
        self.sums, self.out = {}, {}
        for kind in ("body", "hour"):
            if kind == "hour":
                P.set([L.two(t.states[1][0]) for t in P.t], exact=True)
            self.sums[kind] = {k: getattr(P, k) for k in ("h", "hy", "hh", "yy", "q", "noise")}
        self.state("body")

    def state(self, kind):
        for k, v in self.sums[kind].items():
            setattr(self.P, k, v)
        return self.P

    def frame(self, organ, kind):
        """2 x 2: slopes per unit of the body's clock state, or of exp(i w t) of the hour, into slopes per unit of the organ's own clock state."""
        z = np.exp(1j * self.ahead[organ]) / (np.conj(self.a) if kind == "hour" else 1)
        return np.array([[z.real, -z.imag], [z.imag, z.real]])

    def at_hour(self, organ, hour):
        """Clock state of the organ at an hour of the day, in the same frame and unit."""
        z = self.a * np.exp(1j * (np.asarray(hour, float) * C.W24 + self.ahead[organ]))
        return np.stack([z.real, z.imag], -1)

    def _mean(self, organ, kind, get):
        """Inverse-variance mean over the organ's tissues of get(i) -> (slopes, variance)."""
        n, F = len(self.P.all), self.frame(organ, kind)
        num, den = np.zeros((2, n)), np.zeros(n)
        for i in (i for i, o in enumerate(self.organ) if o == organ):
            b, var = get(i)
            at = self.P.pos[i]
            num[:, at] += b / var
            den[at] += 1 / var
        with np.errstate(divide="ignore", invalid="ignore"):
            b, var = np.where(den > 0, num / den, 0), np.where(den > 0, 1 / den, np.inf)
        return F @ b, var * np.linalg.det(F)

    def slopes(self, organ, kind="body", cells=None):
        if (organ, kind) not in self.out or cells is not None:
            P = self.state(kind)
            k = P.cells() if cells is None else cells

            def get(i):
                b, _, S, v = P.beta(i, k)
                Si = np.linalg.inv(S)
                return b, v * np.trace(Si @ P.hh[i][k].sum(0) @ Si)
            b, var = self._mean(organ, kind, get)
            t = pd.DataFrame(dict(re=b[0], im=b[1], var=var), index=P.all)[np.isfinite(var)]
            if cells is not None:
                return t
            self.out[organ, kind] = t
        return self.out[organ, kind]

    def halves(self, organ, kind="body"):
        """List over folds of (genes, r learned without the fold, b in the fold, tie, share of the fold). tie (2 x 2 x genes) = E[r (error of b)'], from the
        covariates both sides lost: r_a b_c - tie_ac is on average r_a times the true slope c."""
        if ("halves", organ, kind) in self.out:
            return self.out["halves", organ, kind]
        P, I, F = self.state(kind), [i for i, o in enumerate(self.organ) if o == organ], self.frame(organ, kind)
        out, n = [], len(P.all)
        for f in range(P.n_folds):
            s = {i: P.split(i, f) for i in I}
            b, noise = self._mean(organ, kind, lambda i: (s[i][0], s[i][1]))
            w = np.zeros((len(I), n))
            for m, i in enumerate(I):
                w[m, P.pos[i]] = 1 / s[i][1]
            w = np.divide(w, w.sum(0), out=np.zeros_like(w), where=w.sum(0) > 0)
            ok = np.isfinite(noise)
            noise = np.where(ok, noise, 1e9)
            size = np.maximum(np.sum(b**2, 0), 1e-12)
            clear = size > noise
            J = np.where(clear, 1 - noise / size, 0) * np.eye(2)[..., None] + np.where(clear, 2 * noise / size**2, 0) * b[:, None] * b[None]      # d r / d b
            bf, tie = np.zeros((2, n)), np.zeros((2, 2, n))
            for m, i in enumerate(I):
                at = P.pos[i]
                bf[:, at] += w[m, at] * (F @ s[i][2])
                tie[..., at] += w[m, at] ** 2 * s[i][3] * np.einsum("abg,bc->acg", J[..., at], F @ s[i][4] @ F.T)
            out.append((P.all[ok], shrink(b, noise)[:, ok], bf[:, ok], tie[..., ok], float(np.mean([s[i][5] for i in I]))))
        self.out["halves", organ, kind] = out
        return out

    def share(self, organ):
        s = [self.A.share[t] for t, o in zip(self.P.names, self.organ) if o == organ]
        return sum(s) / len(s)
