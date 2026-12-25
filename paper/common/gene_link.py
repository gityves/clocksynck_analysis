"""Daily programmes of organs, gene by gene, and how much of them another context keeps (A612).

    y_ig = beta_g . h_i + rest        y: log expression; h: clock state (2 axes) read in OTHER material of the same person, or the hour

One gene is too noisy to read and a sum over all genes drowns in genes that move together. So a programme (which genes, how strongly, at what hour)
is learned in four fifths of the persons and read, as one score per sample, in the last fifth or in other contexts: no person meets itself, the
choice of the genes costs nothing, and without a link the reading is 0 on average. The main axes of expression (cell mix, quality) are taken out of
every tissue; they hold a little of the programme, not the same in every tissue, so both sides read the programme without the axes of both.

    Y = Yardstick(tissues, genes)                  # tissues: list of Tissue (one per organ or several); programmes of every organ in two parts
    common part of organ o      what goes with the clock in the other organs (one vote per organ), turned to the hour of organ o
    own part of organ o         the rest of its programme
    Reading(context, Y, o)      k_common, k_own: parts of the programme kept per unit of the context's own clock state (complex: angle = turned)
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from numba import njit

J = np.array([[0.0, -1.0], [1.0, 0.0]])                                                # a quarter of a turn


def two(z) -> np.ndarray:
    """Complex state -> n x 2."""
    z = np.asarray(z)
    return np.stack([z.real, z.imag], -1).astype(float) if np.iscomplexobj(z) else z.astype(float)


def turn(z) -> np.ndarray:
    """Complex number -> 2 x 2 matrix that turns and scales a programme."""
    z = np.asarray(z)
    return np.real(z)[..., None, None] * np.eye(2) + np.imag(z)[..., None, None] * J


def basis(D) -> np.ndarray:
    U, d, _ = np.linalg.svd(D, full_matrices=False)
    return U[:, d > 1e-8 * d[0]]


def main_axes(Y, k):
    """First k left singular vectors and singular values of samples x genes, from the samples' products: with far more genes than samples much faster than
    an SVD, and it always converges."""
    d, U = np.linalg.eigh(Y @ Y.T)
    return U[:, ::-1][:, :k], np.sqrt(np.maximum(d[::-1][:k], 1e-12))


# ---- contexts ----------------------------------------------------------------------------------------------------------------------------


@dataclass
class Tissue:
    """Raw material of one compartment: `states`: list of (h, noise), noise = 2 x 2 error covariance of h per sample (None: known without error)."""
    name: str
    organ: str
    person: np.ndarray
    Y: pd.DataFrame
    states: list
    design: np.ndarray | None = None
    axes: int = 0
    info: dict = field(default_factory=dict)


class Context:
    """A tissue without the effects of its design and of its `axes` main axes of expression (cell mix, quality; learned from the genes `axes_from`,
    default `genes`, outside `not_axes`), genes and states alike, so that slopes stay right even if an axis holds a part of the state."""

    def __init__(self, t: Tissue, genes, not_axes=(), axes_from=None):
        self.name, self.organ, self.person, self.info = t.name, t.organ, np.asarray(t.person).astype(str), t.info
        self.genes = t.Y.columns if genes is None else t.Y.columns[t.Y.columns.isin(genes)]
        n, all_ = len(t.Y), t.Y.to_numpy(float).copy()
        B = basis(np.ones((n, 1)) if t.design is None else np.c_[np.ones(n), t.design])
        all_ -= B @ (B.T @ all_)
        k, load, use, from_ = min(t.axes, n // 8), np.zeros((0, all_.shape[1])), ~t.Y.columns.isin(list(not_axes)), genes if axes_from is None else axes_from
        use &= True if from_ is None else t.Y.columns.isin(from_)
        if k:
            U, d = main_axes(all_[:, use], k)
            load = (U / d).T @ all_ * use
            B = np.c_[B, U]
            all_ -= U @ (U.T @ all_)
        self.y, self.basis, self.q = all_[:, t.Y.columns.get_indexer(self.genes)].astype(np.float32), B, np.clip(1 - np.sum(B**2, 1), .05, 1)
        self.h = [self.project(h) for h, _ in t.states]
        self.noise = [np.zeros((2, 2)) if e is None else np.asarray(e, float) for _, e in t.states]
        self.axes = load[:, t.Y.columns.get_indexer(self.genes)]                       # axes x genes: loadings of what was taken out

    def columns(self, genes):
        """Position of every one of `genes` here (-1: not measured); kept for the last list."""
        if getattr(self, "_col", (None, None))[0] is not genes:
            self._col = genes, self.genes.get_indexer(genes)
        return self._col[1]

    def loadings(self, genes):
        """axes x `genes` (0 where not measured)."""
        col = self.columns(genes)
        return np.where(col >= 0, self.axes[:, np.maximum(col, 0)], 0) if len(self.axes) else np.zeros((0, len(genes)))

    def project(self, v):
        v = two(v)
        return v - self.basis @ (self.basis.T @ v)

    def S(self, W, s=0) -> np.ndarray:
        """draws x 2 x 2: sum of squares of the state without the error of its reading."""
        h = self.h[s] - (W @ self.h[s] / W.sum(1, keepdims=True))[:, None]
        return np.einsum("dn,dna,dnb->dab", W, h, h) - (W @ self.q)[:, None, None] * self.noise[s]

    def slopes(self, s=0):
        """Per gene: beta (2 x genes) per unit of the noise-free state, chi-square of the link (2 df), residual variance."""
        h, S = self.h[s], self.S(np.ones((1, len(self.h[s]))), s)[0]
        c, df = h.T @ self.y, len(h) - self.basis.shape[1] - 2
        raw = np.linalg.inv(h.T @ h)
        fit = np.einsum("ag,ab,bg->g", c, raw, c)
        v = np.maximum((self.y.astype(float) ** 2).sum(0) - fit, 1e-9) / df
        return np.linalg.solve(S, c), fit / v, v


@njit(cache=True, fastmath=True)
def _test(P, Q, a, A, B, keep):
    """Sum over persons (2 x genes) of X = a P + (A P + B Q) keep, and its chi-square (2 df) with the variance between persons. P, Q: persons x 2 x genes."""
    n, _, G = P.shape
    b, s, x, y, used = np.zeros((2, G)), np.zeros((3, G)), np.zeros(G), np.zeros(G), 0
    for i in range(n):
        some = 0.0
        for g in range(G):
            p, r, u, v = P[i, 0, g], P[i, 1, g], Q[i, 0, g], Q[i, 1, g]
            x[g] = a * p + (A[0, 0] * p + A[0, 1] * r + B[0, 0] * u + B[0, 1] * v) * keep[g]
            y[g] = a * r + (A[1, 0] * p + A[1, 1] * r + B[1, 0] * u + B[1, 1] * v) * keep[g]
            some += abs(x[g]) + abs(y[g])
        if some > 0:
            used += 1
            for g in range(G):
                b[0, g] += x[g]
                b[1, g] += y[g]
                s[0, g] += x[g] * x[g]
                s[1, g] += y[g] * y[g]
                s[2, g] += x[g] * y[g]
    m, z = max(used, 3), np.zeros(G)
    for g in range(G):
        aa, bb, ab = ((s[0, g] - b[0, g] ** 2 / m) * m / (m - 1), (s[1, g] - b[1, g] ** 2 / m) * m / (m - 1), (s[2, g] - b[0, g] * b[1, g] / m) * m / (m - 1))
        det = aa * bb - ab * ab
        if det > 1e-12 * max(aa, bb) ** 2 and det > 0:
            z[g] = (bb * b[0, g] ** 2 + aa * b[1, g] ** 2 - 2 * ab * b[0, g] * b[1, g]) / det
    return b, z


@njit(cache=True, fastmath=True)
def _chi(b0, b1, aa, bb, ab, m):
    """Chi-square (2 df) of a sum over m persons from its two numbers and their squares and product."""
    aa, bb, ab = (aa - b0**2 / m) * m / (m - 1), (bb - b1**2 / m) * m / (m - 1), (ab - b0 * b1 / m) * m / (m - 1)
    det = aa * bb - ab * ab
    return (bb * b0**2 + aa * b1**2 - 2 * ab * b0 * b1) / det if det > 1e-12 * max(aa, bb) ** 2 and det > 0 else 0.0


@njit(cache=True, fastmath=True)
def _choose(P, Q, inside, m, w, group, n, limit):
    """Genes of the common, own and whole programme of an organ, chosen as in `Yardstick._learn` but without each of n groups of persons: n x 3 x genes.
    P: what persons add to beta of the organ, Q: to the sum over the voters (`inside`: with this organ; m: the others). One pass: sums and products of P
    and of the mean M of the others per group."""
    N, _, G = P.shape
    one, prod, used, v, out = np.zeros((n, 4, G)), np.zeros((n, 10, G)), np.zeros((n, 3)), np.zeros((4, G)), np.zeros((n, 3, G), np.bool_)
    for i in range(N):
        j, p, q = group[i], 0.0, 0.0
        for g in range(G):
            for a in (0, 1):
                v[a, g], v[2 + a, g] = P[i, a, g], (Q[i, a, g] - inside * P[i, a, g]) / m
            p += abs(v[0, g]) + abs(v[1, g])
            q += abs(v[2, g]) + abs(v[3, g])
        if p + q == 0:
            continue
        used[j, 0] += q > 0
        used[j, 1] += 1
        used[j, 2] += p > 0
        for a in range(4):
            for g in range(G):
                one[j, a, g] += v[a, g]
        for k, (a, b) in enumerate(((0, 0), (1, 1), (0, 1), (2, 2), (3, 3), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3))):
            for g in range(G):
                prod[j, k, g] += v[a, g] * v[b, g]
    t1, t2, tu = one.sum(0), prod.sum(0), used.sum(0)
    for j in range(n):
        b, s, u, x, y, size = t1 - one[j], t2 - prod[j], np.maximum(tu - used[j], 3), 0.0, 0.0, 0.0
        for g in range(G):
            out[j, 0, g] = _chi(b[2, g], b[3, g], s[3, g], s[4, g], s[5, g], u[0]) > limit
            out[j, 2, g] = _chi(b[0, g], b[1, g], s[0, g], s[1, g], s[2, g], u[2]) > limit
            if out[j, 0, g]:                                                           # size and hour (x + iy) of the common programme in this organ
                x += w[g] * (b[2, g] * b[0, g] + b[3, g] * b[1, g])
                y += w[g] * (b[2, g] * b[1, g] - b[3, g] * b[0, g])
                size += w[g] * (b[2, g] ** 2 + b[3, g] ** 2)
        x, y = x / max(size, 1e-9), y / max(size, 1e-9)
        for g in range(G):
            r, i_ = (x, y) if out[j, 0, g] else (0.0, 0.0)
            P0, P1, P01, M0, M1, M01, P0M0, P0M1, P1M0, P1M1 = s[:, g]
            aa = P0 + r * r * M0 + i_ * i_ * M1 - 2 * r * P0M0 + 2 * i_ * P0M1 - 2 * r * i_ * M01
            bb = P1 + i_ * i_ * M0 + r * r * M1 - 2 * i_ * P1M0 - 2 * r * P1M1 + 2 * r * i_ * M01
            ab = P01 - i_ * P0M0 - r * P0M1 - r * P1M0 + i_ * P1M1 + r * i_ * (M0 - M1) + (r * r - i_ * i_) * M01
            out[j, 1, g] = _chi(b[0, g] - r * b[2, g] + i_ * b[3, g], b[1, g] - i_ * b[2, g] - r * b[3, g], aa, bb, ab, u[1]) > limit
    return out


# ---- the yardstick -------------------------------------------------------------------------------------------------------------------------

PARTS = ("common", "own", "whole")


@njit(cache=True)
def _by_group(V, group, n):
    """organs x persons x 2 x genes -> organs x groups x 2 x genes, sums over persons."""
    out = np.zeros((V.shape[0], n, 2, V.shape[3]), np.float32)
    for o in range(V.shape[0]):
        for i in range(V.shape[1]):
            for x in range(2):
                for g in range(V.shape[3]):
                    out[o, group[i], x, g] += V[o, i, x, g]
    return out


class Yardstick:
    """Programmes of all organs, learned without a fold of persons and read in that fold.

    P[fold]: states x organs x parts x 2 x genes, weights of the scores (0 for genes with p >= cut in the persons learned from);
    E[tissue]: samples x states x organs x parts x 2, each sample scored with the programmes learned without its person.

    Error of the yardstick: every person teaches programmes and is read by others, so persons drawn again with the programmes held give errors that are
    too small (simulated: 0.012 for 0.020). `left_out` gives the programmes learned again, genes chosen again, without one of `groups` groups of persons,
    `left_in` the persons then read; `Draws` turns the estimates without each group, and those of several splits into folds (`seed`), into draws."""

    def __init__(self, tissues, genes, folds=5, seed=0, cut=.003, not_axes=(), voters=None, learn=None, groups=0):
        """learn: states that programmes are learned from (None: all); the others are only read."""
        self.t, self.genes, self.cut = tissues, genes if isinstance(genes, pd.Index) else pd.Index(genes), cut
        self.organ = [t.organ for t in tissues]
        self.organs = sorted(set(self.organ))
        self.voters = [o for o in self.organs if voters is None or o in voters]
        ids = np.unique(np.concatenate([np.asarray(t.person).astype(str) for t in tissues]))
        self.fold = dict(zip(ids, np.random.default_rng([612, seed]).permutation(len(ids)) % folds))
        self.f = [np.array([self.fold[p] for p in np.asarray(t.person).astype(str)]) for t in tissues]
        self.states, learn = range(len(tissues[0].states)), range(len(tissues[0].states)) if learn is None else learn
        G, at = len(self.genes), {p: i for i, p in enumerate(ids)}
        self.y = [np.zeros((len(t.person), G), np.float32) for t in tissues]           # left-out samples, cleaned with what was learned without them
        self.h = [[np.zeros((len(t.person), 2)) for _ in self.states] for t in tissues]
        self.lev = [np.zeros(len(t.person)) for t in tissues]                          # left-out states also carry the error of the coefficients learned without them
        self.noise = [[np.zeros((2, 2)) if e is None else np.asarray(e, float) for _, e in t.states] for t in tissues]
        self.P = np.zeros((folds, len(self.states), len(self.organs), len(PARTS), 2, G), np.float32)
        self.V = [np.zeros((folds, min(t.axes, len(t.person) // 8), G), np.float32) for t in tissues]      # loadings of the axes taken out
        self.at = [np.array([at[p] for p in np.asarray(t.person).astype(str)]) for t in tissues]
        self.groups, self.group = groups, np.random.default_rng([613, seed]).permutation(len(ids)) % max(groups, 1)
        self.sums = np.zeros((folds, len(self.states), len(self.organs), groups, 2, G), np.float32)
        self.w = np.zeros((folds, len(self.organs), G), np.float32)
        self.chosen = np.zeros((folds, len(self.states), len(self.organs), groups, len(PARTS), G), bool)      # genes of the programmes without each group
        raw = [self._raw(t, not_axes) for t in tissues]
        for f in range(folds):
            V = np.zeros((len(self.states), len(self.organs), len(ids), 2, G), np.float32)
            var, count = np.zeros((len(self.organs), G)), np.zeros((len(self.organs), G))
            for k, t in enumerate(tissues):
                a, b = np.flatnonzero(self.f[k] != f), np.flatnonzero(self.f[k] == f)
                o = self.organs.index(t.organ)
                ya, yb, ha, hb, q, self.lev[k][b], V_ = self._clean(raw[k], t, a, b)
                self.V[k][f, :len(V_)] = V_
                self.y[k][b] = yb
                v = (ya**2).sum(0) / q.sum()
                var[o] += v
                count[o] += v > 0
                for s in self.states:
                    self.h[k][s][b] = hb[s]
                    if s not in learn:
                        continue
                    S = ha[s].T @ ha[s] - q.sum() * self.noise[k][s]
                    u = ha[s] @ np.linalg.inv(S) / self.organ.count(t.organ)
                    V[s, o, self.at[k][a]] += u[:, :, None].astype(np.float32) * ya[:, None]
            var = np.where(count > 0, var / np.maximum(count, 1), np.inf)
            self.w[f] = 1 / var
            for s in learn:
                self._learn(f, s, V[s], var)
                if groups:
                    self.sums[f, s] = _by_group(V[s], self.group, groups)
        self.E = [self._score(k) for k in range(len(tissues))]
        self._sums, self._sums_groups, self._left = {}, {}, {}

    def _raw(self, t, not_axes):
        cols = t.Y.columns
        full = t.Y.to_numpy(np.float32)
        return full, self.genes.get_indexer(cols), ~cols.isin(list(not_axes))

    def _clean(self, raw, t, a, b):
        """Design and main axes learned in samples a, taken out of a and b, genes (on the common list) and states."""
        full, col, use = raw
        n = len(full)
        D = np.ones((n, 1)) if t.design is None else np.c_[np.ones(n), t.design]
        D = D[:, np.r_[True, D[a][:, 1:].std(0) > 1e-9]] if D.shape[1] > 1 else D
        inv = np.linalg.pinv(D[a], rcond=1e-6)
        r = full - D @ (inv @ full[a])
        X, k, V = D, min(t.axes, len(a) // 8), np.zeros((0, len(self.genes)), np.float32)
        if k:
            U, d = main_axes(r[a][:, use], k)
            load = r[a][:, use].T @ U / d
            V, at = np.zeros((k, len(self.genes)), np.float32), col[use]
            V[:, at[at >= 0]] = load[at >= 0].T
            score = r[:, use] @ load
            r = r - score @ (np.linalg.pinv(score[a]) @ r[a])
            X = np.c_[D, score]
        inv = np.linalg.pinv(X[a], rcond=1e-6)
        H = [two(h) - X @ (inv @ two(h)[a]) for h, _ in t.states]
        y = np.zeros((n, len(self.genes)), np.float32)
        y[:, col[col >= 0]] = r[:, col >= 0]
        q, M = 1 - np.einsum("ij,ji->i", X[a], inv), X[b] @ inv
        return y[a], y[b], [h[a] for h in H], [h[b] for h in H], q, np.sum((M - M.mean(0)) ** 2, 1), V

    def _learn(self, f, s, V, var):
        """V: organs x persons x 2 x genes, what every person adds to beta of an organ."""
        vote = [self.organs.index(o) for o in self.voters]
        all_, w = V[vote].sum(0), 1 / var
        for o, name in enumerate(self.organs):
            inside = o in vote
            m, one = len(vote) - inside, np.ones(len(w[o]), np.float32)
            bc, zc = _test(V[o], all_, 0.0, np.eye(2) * -inside / m, np.eye(2) / m, one)      # mean of the other organs
            keep = zc > -2 * np.log(self.cut)
            wc = w[o] * keep
            b, z = _test(V[o], all_, 1.0, np.zeros((2, 2)), np.zeros((2, 2)), one)
            lam = np.sum(wc * np.conj(bc[0] + 1j * bc[1]) * (b[0] + 1j * b[1])) / max(np.sum(wc * np.sum(bc**2, 0)), 1e-9)
            L = turn(lam)
            own = _test(V[o], all_, 1.0, L * inside / m, -L / m, keep.astype(np.float32))      # V[o] - L (mean of the others) keep
            for part, (beta, z) in enumerate(((L @ bc, zc), own, (b, z))):
                self.P[f, s, o, part] = beta * w[o] * (z > -2 * np.log(self.cut))
            if self.groups:
                self.chosen[f, s, o] = _choose(V[o], all_, float(inside), float(m), w[o], self.group, self.groups, -2 * np.log(self.cut))

    def _score(self, k):
        """Samples of tissue k on all programmes learned without them."""
        out = np.zeros((len(self.y[k]), *self.P.shape[1:-1]))
        for f, P in enumerate(self.P):
            b, flat = np.flatnonzero(self.f[k] == f), P.reshape(-1, P.shape[-1])
            g = np.flatnonzero(np.any(flat != 0, 0))
            out[b] = (self.y[k][np.ix_(b, g)] @ flat[:, g].T).reshape(len(b), *P.shape[:-1])
        return out

    def mean_programme(self, organ, s=0) -> np.ndarray:
        """parts x 2 x genes, mean over folds: for contexts that hold none of the persons."""
        return self.P[:, s, self.organs.index(organ)].mean(0)

    def left_out(self, organ, s=0):
        """Programmes of an organ learned without one group of persons, genes chosen again: folds x (groups * parts) x 2 x genes."""
        if (organ, s) in self._left:
            return self._left[organ, s]
        o, vote = self.organs.index(organ), [self.organs.index(v) for v in self.voters if v != organ]
        out = np.zeros((len(self.P), self.groups, len(PARTS), 2, len(self.genes)), np.float32)
        for f, A in enumerate(self.sums[:, s]):
            keep = self.chosen[f, s, o]                                                # groups x parts x genes
            c, b = (A[vote].sum((0, 1)) - A[vote].sum(0)) / len(vote), A[o].sum(0) - A[o]      # groups x 2 x genes
            wc = self.w[f, o] * keep[:, 0]
            lam = np.sum(wc * (c[:, 0] - 1j * c[:, 1]) * (b[:, 0] + 1j * b[:, 1]), 1) / np.maximum(np.sum(wc * np.sum(c**2, 1), 1), 1e-9)
            c = turn(lam).astype(np.float32) @ c * keep[:, None, 0]
            out[f] = np.stack([c, (b - c) * keep[:, None, 1], b * keep[:, None, 2]], 1) * self.w[f, o]
        self._left = {(organ, s): out.reshape(len(self.P), -1, *out.shape[-2:])}       # the last one is kept: contexts come organ by organ
        return self._left[organ, s]

    def left_in(self):
        """List over tissues, groups x samples: 1 for the persons that stay."""
        return [(self.group[i] != np.arange(self.groups)[:, None]).astype(float) for i in self.at]

    def _groups_by_gene(self, s):
        """organs x folds x groups x 2 x genes: `_by_gene` without each group of persons."""
        if s not in self._sums_groups:
            n_f, n_g, use = len(self.P), self.groups, [k for k in range(len(self.t)) if np.any(self.h[k][s])]
            T = np.zeros((len(self.organs), n_f, n_g, 2, len(self.genes)), np.float32)
            for k in use:
                S, part, group = 0, np.zeros((n_f, n_g, 2, len(self.genes)), np.float32), self.group[self.at[k]]
                for f in range(n_f):
                    b = np.flatnonzero(self.f[k] == f)
                    w = (group[b] != np.arange(n_g)[:, None]).astype(float)           # groups x samples: 1 for the persons that stay
                    d = (self.h[k][s][b] - (w @ self.h[k][s][b] / np.maximum(w.sum(1), 1e-9)[:, None])[:, None]) * w[:, :, None]
                    S = S + np.einsum("gna,gnb->gab", d, d) - (np.maximum(w.sum(1) - 1, 0) + w @ self.lev[k][b])[:, None, None] * self.noise[k][s]
                    part[f] = (np.moveaxis(d, 1, 2).reshape(2 * n_g, -1).astype(np.float32) @ self.y[k][b]).reshape(n_g, 2, -1)
                T[self.organs.index(self.organ[k])] += np.linalg.inv(S).astype(np.float32) @ part / sum(self.organ[j] == self.organ[k] for j in use)
            self._sums_groups[s] = T
        return self._sums_groups[s]

    def read_groups(self, g, P, s=0):
        """`read` for the programmes of `left_out`, each in the persons that stay: organs x groups x parts x 2 x 2."""
        T = self._groups_by_gene(s)
        P = P.reshape(len(P), self.groups, -1, len(g))                                 # folds x groups x (parts * 2) x genes
        out, full = np.zeros((len(self.organs), self.groups, P.shape[2] // 2, 2, 2)), np.zeros((P.shape[2], len(self.genes)), np.float32)
        for f in range(len(P)):
            for a in range(self.groups):
                full[:, g] = P[f, a]
                out[:, a] += (T[:, f, a].reshape(-1, len(self.genes)) @ full.T).reshape(len(T), 2, -1, 2).transpose(0, 2, 1, 3)
        return out

    def reference_groups(self, organ, s=0, learned=None):
        """`reference` without each group of persons: groups x (common, own) x parts x 2 x 2."""
        P = self.left_out(organ, s if learned is None else learned)
        g = np.flatnonzero(np.any(P != 0, (0, 1, 2)))
        return self.split(self.read_groups(g, P[..., g], s), organ)[0]

    def weights(self, n, rng):
        """List over tissues, draws x samples; row 0: ones; then persons drawn with replacement."""
        ids = 1 + max(i.max() for i in self.at)
        W = np.r_[np.ones((1, ids)), np.random.default_rng(rng).multinomial(ids, np.ones(ids) / ids, size=n)]
        return [W[:, i] for i in self.at]

    def slopes(self, E, W, s=0):
        """organs x draws x ... x 2 x 2: slope of the scores E (list over tissues, samples x ... x 2) on state s, mean over the tissues of an organ (those
        where this state is read; nan: none)."""
        out, use = [np.nan] * len(self.organs), [k for k in range(len(E)) if np.any(self.h[k][s])]
        n = pd.Series([self.organ[k] for k in use]).value_counts()
        for k in use:
            e, h, S, C = E[k], self.h[k][s], 0, 0
            flat = e.reshape(len(e), -1)
            for f in range(len(self.P)):
                b = self.f[k] == f
                w = W[k][:, b]
                m = np.maximum(w.sum(1), 1e-9)[:, None]
                d = h[b] - (w @ h[b] / m)[:, None]
                S = S + np.einsum("dn,dna,dnb->dab", w, d, d) - (np.maximum(w.sum(1) - 1, 0) + w @ self.lev[k][b])[:, None, None] * self.noise[k][s]
                C = C + np.einsum("dna,nm->dam", w[:, :, None] * d, flat[b])
            B = np.linalg.solve(S, C).reshape(len(S), 2, *e.shape[1:])                 # draws x 2 (state) x ... x 2 (score)
            o = self.organs.index(self.organ[k])
            out[o] = (0 if np.isscalar(out[o]) else out[o]) + np.moveaxis(B, 1, -2) / n[self.organ[k]]
        shape = next(x.shape for x in out if not np.isscalar(x))
        return np.stack([np.full(shape, np.nan) if np.isscalar(x) else x for x in out])

    def _by_gene(self, s):
        """organs x folds x 2 x genes: what the persons of every fold add to the slope of a gene on state s (each person once)."""
        if s not in self._sums:
            T = np.zeros((len(self.organs), len(self.P), 2, len(self.genes)))
            for k, a in enumerate(self.organ):
                S = 0
                part = []
                for f in range(len(self.P)):
                    b = self.f[k] == f
                    d = self.h[k][s][b] - (self.h[k][s][b].mean(0) if b.any() else 0)
                    S = S + d.T @ d - (max(b.sum() - 1, 0) + self.lev[k][b].sum()) * self.noise[k][s]
                    part.append(d.T @ self.y[k][b])
                T[self.organs.index(a)] += np.linalg.inv(S) @ np.stack(part) / self.organ.count(a)
            self._sums[s] = T
        return self._sums[s]

    def without(self, organ, P, genes, axes):
        """Programmes P (folds x n x 2 x genes) on the genes a context measures, without the axes taken out of the organ here and out of the context
        (`axes`: axes x genes): (genes used, programmes). In both places the scores of this programme are those of the raw data."""
        g = genes if getattr(genes, "dtype", None) == int else np.flatnonzero(self.genes.isin(genes))
        P = P[..., g].astype(np.float32)
        here = [k for k, a in enumerate(self.organ) if a == organ]
        for f in range(len(P)):
            A = np.concatenate([self.V[k][f][:, g] for k in here] + [axes[:, g]]).astype(float)
            if len(A):
                e, u = np.linalg.eigh(A @ A.T)
                ok = e > 1e-6 * e[-1]
                Q = ((u[:, ok] / np.sqrt(e[ok])).T @ A).astype(np.float32)
                P[f] -= (P[f] @ Q.T) @ Q
        return g, P

    def read(self, g, P, W=None, s=0):
        """Slopes of programmes P (folds x n x 2 x len(g), those of fold f read in the persons left out there; g: their genes) on state s:
        organs x draws x n x 2 x 2."""
        if W is None:
            return np.einsum("ofag,fnbg->onab", self._by_gene(s)[..., g], P, optimize=True)[:, None]
        E = [np.zeros((len(y), *P.shape[1:3])) for y in self.y]
        for k, y in enumerate(self.y):
            for f in range(len(P)):
                b = np.flatnonzero(self.f[k] == f)
                E[k][b] = (y[np.ix_(b, g)] @ P[f].reshape(-1, len(g)).T.astype(np.float32)).reshape(len(b), *P.shape[1:3])
        return self.slopes(E, W, s)

    def split(self, B, organ, lam=None):
        """Readings of all organs (`read`) -> draws x (common, own) x n x 2 x 2 of one organ. lam: size and hour of the common programme there over the
        other organs (None: from the first programme, the common one)."""
        others, mine = np.mean([B[self.organs.index(a)] for a in self.voters if a != organ], 0), B[self.organs.index(organ)]
        lam = ratio(mine[:, 0], others[:, 0]) if lam is None else lam
        common = turn(lam)[:, None] @ others
        return np.stack([common, mine - common], 1), lam

    def reference(self, organ, W=None, s=0, learned=None):
        """What the programmes of an organ (learned on state `learned`) read in the persons left out, split in the two parts: draws x (common, own) x
        parts x 2 x 2; lam."""
        o, l_ = self.organs.index(organ), s if learned is None else learned
        return self.split(self.slopes([e[:, l_, o] for e in self.E], self.weights(0, 0) if W is None else W, s), organ)


def copy_rows(c: Context, k) -> Context:
    """A context with a part of its samples (what was taken out was learned on all of them)."""
    import copy
    d = copy.copy(c)
    d.person, d.y, d.q, d.h = c.person[k], c.y[k], c.q[k], [h[k] - h[k].mean(0) for h in c.h]
    d.project = lambda v: two(v) - two(v).mean(0)
    return d


def ratio(B, A):
    """Complex k with B ~ turn(k) A (last two axes 2 x 2)."""
    d = np.sum(A**2, (-2, -1))
    return (np.sum(A * B, (-2, -1)) + 1j * np.sum((J @ A) * B, (-2, -1))) / np.where(d > 0, d, np.nan)


# ---- a context against the yardstick ------------------------------------------------------------------------------------------------------------


class Reading:
    """Programmes read in a context that holds none of the yardstick's persons, and in the yardstick, on the same genes and without the axes of both.
    programme: folds x n x 2 x genes, or n x 2 x genes if learned outside the yardstick (default: common, own and whole programme of the organ).
    quick: the programmes as learned, axes left in (k a few % low or high; enough to compare organs)."""

    def __init__(self, c: Context, Y: Yardstick, organ: str, s=0, learned=0, programme=None, quick=False):
        P = Y.P[:, learned, Y.organs.index(organ)] if programme is None else programme
        P = np.broadcast_to(P, (len(Y.P), *P.shape)) if P.ndim == 3 else P
        self.c, self.s, self.Y, self.organ, col = c, s, Y, organ, c.columns(Y.genes)
        if quick:
            self.g = np.flatnonzero((col >= 0) & np.any(P != 0, (0, 1, 2)))
            self.P = P[..., self.g]
        else:
            self.g, self.P = Y.without(organ, P, np.flatnonzero(col >= 0), c.loadings(Y.genes))
        self.e = (c.y[:, col[self.g]] @ self.P.mean(0).reshape(-1, len(self.g)).T).reshape(len(c.y), *P.shape[1:3]).astype(float)
        self.scale = 1 / np.maximum(self.e.var((0, 2)), 1e-12)                         # per programme: noise of the scores

    def reference(self, W=None, lam=None):
        """The yardstick's reading of these programmes: draws x (common, own) x n x 2 x 2; lam."""
        return self.Y.split(self.Y.read(self.g, self.P, W), self.organ, lam)

    def without_groups(self, w):
        """Equations (as `equations`, one draw of weights w) with the yardstick learned without each of its groups of persons: groups x 4 x 4, groups x 4."""
        R, n = Reading(self.c, self.Y, self.organ, self.s, programme=self.Y.left_out(self.organ)), self.Y.groups
        ref = self.Y.split(self.Y.read_groups(R.g, R.P), self.organ)[0]
        C, S, size = R.moments(w)
        C, scale = C[0].reshape(n, -1, 2, 2)[:, :2], R.scale.reshape(n, -1)[:, :2]
        A = self.regressors(np.broadcast_to(S, (n, 2, 2)), ref)
        return np.einsum("diqx,djqx,dq->dij", A, A, scale) / size, np.einsum("diqx,dqx,dq->di", A, C.reshape(n, 2, 4), scale) / size

    def moments(self, W):
        """draws x parts x 2 x 2: sums of products of state and scores; draws x 2 x 2: S; draws: sum of squares of the state as read."""
        h = self.c.h[self.s] - (W @ self.c.h[self.s] / W.sum(1, keepdims=True))[:, None]
        return np.einsum("dn,dna,npx->dpax", W, h, self.e, optimize=True), self.c.S(W, self.s), np.einsum("dn,dna->d", W, h**2)

    @staticmethod
    def regressors(S, ref):
        """What k = 1 of each part would give for the products of state and scores: draws x (common re, im, own re, im) x scores x 4."""
        A = np.stack([S[:, None, None] @ ref[:, :, :2], S[:, None, None] @ (J @ ref[:, :, :2])], 2)
        return A.reshape(len(A), 4, 2, 4)

    def equations(self, W, ref):
        """Least squares for (k_common, k_own), over the error of the products (it goes with the sum of squares of the state as read): normal matrix
        (draws x 4 x 4), right side (draws x 4). Summed over contexts they give the pooled k; a context whose clock hardly varies adds little.
        ref: draws (or 1) x 2 x parts x 2 x 2."""
        C, S, size = self.moments(W)
        A, c = self.regressors(S, ref), C[:, :2].reshape(len(C), 2, 4)
        return np.einsum("diqx,djqx,q->dij", A, A, self.scale[:2]) / size[:, None, None], np.einsum("diqx,dqx,q->di", A, c, self.scale[:2]) / size[:, None]


def own_clock(c: Context, waveform, counts=None):
    """State 0 of a context := the state of `waveform`'s genes in the same samples (cleaned like all genes), with the covariance of its error."""
    from common import clock_outputs as C
    g = [i for i, name in enumerate(waveform.genes) if name in c.genes]
    w = C.restrict(waveform, set(c.genes))
    X = C.Expression(pd.DataFrame(c.y[:, c.genes.get_indexer(w.genes)].astype(float), columns=list(w.genes)), None, counts)
    lab = np.zeros(len(c.y), int)
    x = C._set_terms(X, w, lab)[0]
    M, N = C.state_covariance(X, w, lab)
    c.h, c.noise = [c.project(x)], [N / c.q.mean()]
    c.reliability = float(np.trace(M) / max(np.trace(M + N), 1e-12))
    c.clock_genes = len(g)
    return c


def solve(N, b) -> np.ndarray:
    """draws x (common, own), complex."""
    x = np.linalg.solve(N, b[..., None])[..., 0]
    return x[..., [0, 2]] + 1j * x[..., [1, 3]]


class Draws:
    """Draws of a quantity read on several yardsticks (splits into folds): row 0 the mean over the splits, then n values with the error of the persons
    read (`persons`: splits x (1 + n) x ..., the yardsticks held), of the yardstick's persons (`groups`: splits x groups x ..., learned without each:
    delete-a-group jackknife) and of the split. The same random numbers for every quantity, so that differences between them are right."""

    def __init__(self, n, groups, splits, rng):
        rng = np.random.default_rng(rng)
        self.a, self.b = rng.standard_normal((n, groups)), rng.standard_normal((n, splits))

    def __call__(self, persons, groups=None):
        k = np.asarray(persons)
        v = k.mean(0) if k.shape[1] > 1 else np.repeat(k.mean(0), 1 + len(self.a), 0)
        if groups is not None:
            d = np.asarray(groups).mean(0)
            v[1:] += np.tensordot(self.a, d - d.mean(0), 1) * np.sqrt((len(d) - 1) / len(d))
        if len(k) > 1:
            v[1:] += np.tensordot(self.b, k[:, 0] - k[:, 0].mean(0), 1) / np.sqrt(len(k) * (len(k) - 1))
        return v


def interval(v):
    """95 % interval from draws (row 0: the estimate): the estimate plus and minus half the width of the middle 95 % of the resampled values. Drawing persons
    again adds noise to the state itself and shifts all values by up to half an error (simulated programmes: percentiles held the truth in 85 to 90 %,
    centred intervals in 95 to 97 %)."""
    q = np.nanquantile(v[1:], [.025, .975], 0)
    return np.stack([v[0] - (q[1] - q[0]) / 2, v[0] + (q[1] - q[0]) / 2])


def person_weights(contexts, n: int, rng) -> list[np.ndarray]:
    """Row 0: ones; rows 1..n: persons drawn with replacement, the same draw in every context."""
    P = np.unique(np.concatenate([c.person for c in contexts]))
    W = np.r_[np.ones((1, len(P))), np.random.default_rng(rng).multinomial(len(P), np.ones(len(P)) / len(P), size=n)]
    at = {p: i for i, p in enumerate(P)}
    return [W[:, [at[p] for p in c.person]] for c in contexts]
