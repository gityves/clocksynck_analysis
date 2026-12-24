"""Every gene against a clock state, in any context (organ, cell type, cohort, arm of an experiment), and products of two such links in which
no person meets itself, so that they carry no noise (A612).

    y_ig = beta_g . h_i + rest        y: log expression; h: clock state (2 axes) read in OTHER material of the same person, or the hour

One gene is too noisy to read; a sum over thousands of genes is not. For contexts a, b and a set of genes s

    B_ab(s) = sum_{g in s} w_g beta_ag beta_bg'        (2 x 2)

is estimated from pairs of different persons only. From it, without choosing "rhythmic genes" first:

    strength(a)      tr B_aa                                    how much of the set goes with the clock
    alike(a, b)      tr B_ab / sqrt(tr B_aa tr B_bb)            1: the same outputs in the same proportions at the same hours; 0: unrelated
    kept(c, ref)     slope of c's covariances on those expected from ref's programme and c's own clock state: 1 = the whole programme of ref

    c = Context(name, person, Y, h, S_noise=..., design=..., axes=10)
    K = Pair(a, b, sets)                                         # sets: genes x sets, weights (0: not in the set)
    K.moments(Wa, Wb)                                            # draws x sets x 2 x 2
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd


def two(z) -> np.ndarray:
    """Complex state -> n x 2."""
    z = np.asarray(z)
    return np.stack([z.real, z.imag], -1).astype(float) if np.iscomplexobj(z) else z.astype(float)


@dataclass
class Context:
    """Genes and clock state of one context, both without the effect of `design` (covariates, dummies of strata), of the intercept and of the
    `axes` main axes of expression (cell mix, tissue quality; learned from the genes in `axes_from`). `h2`: a second, independent reading of
    the state (its noise then drops out of `S`); else `noise`: 2 x 2 noise covariance of h per sample (0: known hours)."""
    name: str
    person: np.ndarray
    Y: pd.DataFrame
    h: np.ndarray
    h2: np.ndarray | None = None
    noise: np.ndarray | None = None
    design: np.ndarray | None = None
    axes: int = 0
    axes_from: np.ndarray | None = None
    info: dict = field(default_factory=dict)

    def __post_init__(self):
        self.person, n = np.asarray(self.person).astype(str), len(self.Y)
        y = np.array(self.Y, float)
        D = np.ones((n, 1)) if self.design is None else np.c_[np.ones(n), np.asarray(self.design, float)]
        B = self._basis(D)
        y -= B @ (B.T @ y)
        k = min(self.axes, n // 8)
        if k:
            use = np.ones(y.shape[1], bool) if self.axes_from is None else np.asarray(self.axes_from, bool)
            U = np.linalg.svd(y[:, use], full_matrices=False)[0][:, :k]
            y -= U @ (U.T @ y)
            B = np.c_[B, U]
        self.genes, self.y = pd.Index(self.Y.columns), y.astype(np.float32)
        self.Y, self.rank = None, B.shape[1]
        self.q = np.clip(1 - np.sum(B**2, 1), 0.05, 1)                                 # what is left of a sample's own noise
        self.basis = B
        self.set_state(self.h, self.h2)

    @staticmethod
    def _basis(D):
        U, d, _ = np.linalg.svd(D, full_matrices=False)
        return U[:, d > 1e-8 * d[0]]

    def project(self, v):
        v = two(v)
        return v - self.basis @ (self.basis.T @ v)

    def set_state(self, h, h2=None):
        self.h, self.h2 = self.project(h), None if h2 is None else self.project(h2)
        return self

    def S(self, W=None) -> np.ndarray:
        """Draws x 2 x 2: sum of squares of the state without the noise of its reading."""
        W = np.ones((1, len(self.h))) if W is None else W
        h = self.h - (W @ self.h / W.sum(1, keepdims=True))[:, None]                   # draws x n x 2
        if self.h2 is not None:
            g = self.h2 - (W @ self.h2 / W.sum(1, keepdims=True))[:, None]
            M = np.einsum("dn,dna,dnb->dab", W, h, g)
            return (M + M.transpose(0, 2, 1)) / 2
        M = np.einsum("dn,dna,dnb->dab", W, h, h)
        return M if self.noise is None else M - (W @ self.q)[:, None, None] * np.asarray(self.noise)

    def slopes(self, S=None) -> np.ndarray:
        """2 x genes: beta (per unit of the noise-free state)."""
        return np.linalg.solve(self.S()[0] if S is None else S, self.h.T @ self.y)

    def column(self, genes) -> np.ndarray:
        """Positions of `genes`, -1 when not measured."""
        return self.genes.get_indexer(genes)


class Pair:
    """Sums over gene sets of the products of the links of two contexts, pairs of different persons only."""

    def __init__(self, a: Context, b: Context, genes, sets: np.ndarray):
        """genes: names measured in both; sets: genes x sets (weights)."""
        self.a, self.b, sets = a, b, np.asarray(sets, np.float32).reshape(len(genes), -1)
        ya, yb = a.y[:, a.column(genes)], b.y[:, b.column(genes)]
        same = a.person[:, None] == b.person[None]
        self.K = np.stack([np.where(same, 0.0, (ya * sets[:, s]) @ yb.T) for s in range(sets.shape[1])]).astype(np.float32)      # sets x n_a x n_b
        # taking out covariates and axes ties the noise of different samples together (by minus the leverage): given back on the diagonal
        self.own = np.stack([(ya**2 @ sets[:, s]) * (1 - 1 / a.q) for s in range(sets.shape[1])]) if a is b else None
        self.same = same
        self.genes = len(genes)

    def moments(self, Wa=None, Wb=None, ha=None, hb=None) -> np.ndarray:
        """draws x sets x 2 x 2: sum_g w_g c_ag c_bg', c: covariance (sum) of gene and state. ha, hb: draws x n x 2 (states exchanged)."""
        a, b = self.a, self.b
        A, B = (self._weighted(c, W, h) for c, W, h in ((a, Wa, ha), (b, Wb, hb)))
        M = np.einsum("dna,snm,dmb->dsab", A, self.K, B, optimize=True)
        if self.own is not None:                                                       # weight w, not w^2: a person drawn twice is not two pairs
            u = A if Wa is None else A / np.sqrt(np.maximum(Wa, 1e-9))[:, :, None]
            M = M + np.einsum("dna,sn,dnb->dsab", u, self.own, u, optimize=True)
        return M / self.lost()

    @staticmethod
    def _weighted(c, W, h):
        h = c.h[None] if h is None else h
        if W is None:
            return h - h.mean(1, keepdims=True)
        return W[:, :, None] * (h - np.einsum("dn,dna->da", W, np.broadcast_to(h, (len(W), *h.shape[1:])))[:, None] / W.sum(1)[:, None, None])

    def lost(self):
        """Part of the products of states that is left once pairs of one person are out (1 for contexts without common persons)."""
        a2, b2 = np.sum(self.a.h**2, 1), np.sum(self.b.h**2, 1)
        return float(1 - (a2 @ self.same @ b2) / (a2.sum() * b2.sum()))


# ---- readings -------------------------------------------------------------------------------------------------------------------------


def programme(M, Sa, Sb) -> np.ndarray:
    """B_ab (draws x sets x 2 x 2) from moments and the noise-free states."""
    return np.linalg.inv(Sa)[:, None] @ M @ np.linalg.inv(Sb)[:, None]


def strength(M, Sa, Sb=None) -> np.ndarray:
    return np.trace(programme(M, Sa, Sa if Sb is None else Sb), axis1=2, axis2=3)


def kept(M_cr, M_rr, S_c, S_r) -> np.ndarray:
    """draws x sets: how much of ref's programme context c shows per unit of its own clock state (1: all of it). Expected covariances of c:
    S_c beta_r. No division by S_c: axes along which c's state does not vary say nothing and count nothing."""
    P = np.linalg.inv(S_r)[:, None] @ np.swapaxes(S_c[:, None], 2, 3)
    top = np.trace(M_cr @ P, axis1=2, axis2=3)
    return top / np.trace(np.swapaxes(P, 2, 3) @ M_rr @ P, axis1=2, axis2=3)


def alike(M_ab, M_aa, M_bb, S_a, S_b) -> np.ndarray:
    s = np.trace(programme(M_ab, S_a, S_b), axis1=2, axis2=3)
    d = strength(M_aa, S_a) * strength(M_bb, S_b)
    return s / np.sqrt(np.where(d > 0, d, np.nan))


# ---- resampling ------------------------------------------------------------------------------------------------------------------------


def person_weights(contexts, n: int, rng, strata=None) -> list[np.ndarray]:
    """Row 0: ones; rows 1..n: persons drawn with replacement, the same draw in every context (within `strata`: person -> group)."""
    rng = np.random.default_rng(rng)
    P = np.unique(np.concatenate([c.person for c in contexts]))
    g = np.zeros(len(P), int) if strata is None else pd.factorize(pd.Series(P).map(strata))[0]
    W = np.ones((n + 1, len(P)))
    for v in np.unique(g):
        k = np.flatnonzero(g == v)
        W[1:, k] = rng.multinomial(len(k), np.ones(len(k)) / len(k), size=n)
    at = {p: i for i, p in enumerate(P)}
    return [W[:, [at[p] for p in c.person]] for c in contexts]


def exchanged(c: Context, n: int, rng, raw=None) -> np.ndarray:
    """n x samples x 2: states exchanged between the samples of the context (the effect of the design is taken out again)."""
    rng = np.random.default_rng(rng)
    h = c.h if raw is None else two(raw)
    return np.stack([c.project(h[rng.permutation(len(h))]) for _ in range(n)])


def gene_scale(contexts, genes) -> pd.Series:
    """Usual SD of each gene over contexts (median); weights of the sums are 1 / SD^2, so that a gene counts by its signal against its noise."""
    out = {c.name: pd.Series(np.sqrt((c.y.astype(float) ** 2).sum(0) / max(len(c.y) - c.rank, 1)), index=c.genes).reindex(genes) for c in contexts}
    return pd.DataFrame(out).median(axis=1)
