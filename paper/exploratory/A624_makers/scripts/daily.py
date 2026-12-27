"""A624: statistics of daily genes sorted by the cell type that makes them. Used by `power624.py` (exchanged donors, planted programmes) and `a624.py`
(scoring); both hand in the donors' clock states, so nothing here knows whether a state is real.

    A = Atlas()                            shares of every gene per tissue, cell types under one name in all organs
    P = Panel(tissues, A)                  GTEx tissues of sudden deaths (`contexts.organs`), cleaned once: y without design and main axes
    P.set(states)                          states of the donors: list of n x 2 arrays, one per tissue (default: as read)
    P.beta(t, keep)                        slopes from the persons `keep` (weights), 2 x genes
    supporting(P, ...), kept(P, ...)       H624.2, H624.3

Slopes: y_ig = beta_g . h_i + rest, h without the error of its reading (as `gene_link.Context`).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlases as AT  # noqa: E402
import contexts as X  # noqa: E402
import makers as K  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

ONE_NAME = {"mural cell": "smooth muscle", "pericyte": "smooth muscle", "smooth muscle": "smooth muscle", "keratinocyte": "stratified epithelium", "squamous epithelium": "stratified epithelium"}
SUPPORT = ["endothelium", "fibroblast", "macrophage", "smooth muscle"]
ONLY, TIMES, LOW = .8, 3.0, 3.0                                                        # share and fold of a cell type's own genes; CPM in the map
MAP_ORGAN = {t: o for o, d in AT.ORGANS.items() for t in d["gtex"]}


class Atlas:
    """share[tissue]: genes x cell types (own names); common[tissue]: the same with cell types under one name; own[tissue]: gene -> cell type or None."""

    def __init__(self, M=None):
        self.maps = M or K.maps()
        self.share, self.common, self.own = {}, {}, {}
        for o, m in self.maps.items():
            v = np.sort(m.level.to_numpy(), 1)
            fold = pd.Series((v[:, -1] + 1) / (v[:, -2] + 1), index=m.level.index)
            top = m.level.idxmax(1)
            ok = (m.level.max(1) >= LOW) & ~m.level.index.str.match(K.SKIP)
            for t in m.weight:
                s = m.share(t)[ok]
                self.share[t] = s
                self.common[t] = s.T.groupby(lambda c: ONE_NAME.get(c, c)).sum().T
                f = fold[ok]
                self.own[t] = s.idxmax(1).where((s.max(1) >= ONLY) & (f >= TIMES) & (s.idxmax(1) == top[ok]))


class Panel:
    def __init__(self, tissues, atlas: Atlas, axes=X.AXES, folds=5, groups=20, seed=0, amounts=False):
        self.t, self.atlas = [t for t in tissues if t.info["tissue"] in atlas.share], atlas
        self.names = [t.info["tissue"] for t in self.t]
        self.organ = [t.organ for t in self.t]
        self.person = [np.asarray(t.person).astype(str) for t in self.t]
        everyone = np.unique(np.concatenate(self.person))
        rng = np.random.default_rng([624, seed])
        self.fold = dict(zip(everyone, rng.permutation(len(everyone)) % folds))
        self.group = dict(zip(everyone, rng.permutation(len(everyone)) % groups))
        self.n_folds, self.n_groups = folds, groups
        self.c, self.genes, self.pos = [], [], []
        for t in self.t:
            Y = t.Y.copy()
            Y.columns = [canonical(c) for c in Y.columns]
            Y = Y.loc[:, ~Y.columns.duplicated() & ~Y.columns.isin(C.EXCLUDED) & ~Y.columns.str.match(K.SKIP)]
            design = t.design if not amounts else np.c_[t.design, self.amount(Y, t.design, atlas.own[t.info["tissue"]])[1]]
            c = L.Context(L.Tissue(t.name, t.organ, t.person, Y, t.states, design, axes, t.info), None)
            self.c.append(c)
            self.genes.append(c.genes)
        self.all = pd.Index(sorted(set().union(*self.genes)))
        self.pos = [self.all.get_indexer(g) for g in self.genes]
        self.set()

    @staticmethod
    def amount(Y, design, own, least=8):
        """(cell types, samples x cell types): amount of every cell type = mean of its own genes, each in units of its spread; design taken out."""
        B = L.basis(np.c_[np.ones(len(Y)), design])
        g = own.reindex(Y.columns)
        cells = [k for k, n in g.value_counts().items() if n >= least]
        out = []
        for k in cells:
            z = Y.loc[:, (g == k).to_numpy()].to_numpy(float)
            z = z - B @ (B.T @ z)
            out.append((z / z.std(0)).mean(1))
        return cells, np.stack(out, 1) if out else np.zeros((len(Y), 0))

    def set(self, states=None, extra=None, exact=False):
        """States as read (n x 2 per tissue; design and axes are taken out here); `extra`: slopes planted, list of (true state n x 2, 2 x own genes);
        `exact`: states without error (hours)."""
        self.h, self.y, self.noise = [], [], []
        for i, c in enumerate(self.c):
            h = c.h[0] if states is None else c.project(states[i])
            y = c.y if extra is None else c.y + (c.project(extra[i][0]) @ extra[i][1]).astype(np.float32)
            self.h.append(h), self.y.append(y), self.noise.append(np.zeros((2, 2)) if exact else c.noise[0])
        self.F = [np.array([self.fold[p] for p in q]) for q in self.person]
        self.G = [np.array([self.group[p] for p in q]) for q in self.person]
        # sums per fold x group of persons: every subset of persons is a sum of these cells
        self.hy, self.hh, self.yy, self.q = [], [], [], []
        for i, (h, y) in enumerate(zip(self.h, self.y)):
            cell = self.F[i] * self.n_groups + self.G[i]
            n = self.n_folds * self.n_groups
            hy, hh, yy, q = np.zeros((n, 2, y.shape[1]), np.float32), np.zeros((n, 2, 2)), np.zeros((n, y.shape[1]), np.float32), np.zeros(n)
            for k in np.unique(cell):
                j = cell == k
                hy[k], hh[k], yy[k], q[k] = h[j].T @ y[j], h[j].T @ h[j], (y[j] ** 2).sum(0), self.c[i].q[j].sum()
            self.hy.append(hy), self.hh.append(hh), self.yy.append(yy), self.q.append(q)
        return self

    def cells(self, folds=None, without=None):
        k = np.arange(self.n_folds * self.n_groups)
        ok = np.ones(len(k), bool) if folds is None else np.isin(k // self.n_groups, folds)
        return ok if without is None else ok & (k % self.n_groups != without)

    def beta(self, i, cells=None):
        """(slopes 2 x genes of tissue i, their chi-square (2 df), sum of squares S of the state without its error, n) from these cells of persons."""
        k = self.cells() if cells is None else cells
        hy, hh, yy, n = self.hy[i][k].sum(0), self.hh[i][k].sum(0), self.yy[i][k].sum(0), self.q[i][k].sum()
        S = hh - n * self.noise[i]
        e, w = np.linalg.eigh(S)
        S = (w * np.maximum(e, .05 * np.trace(hh))) @ w.T
        fit = np.einsum("ag,ab,bg->g", hy, np.linalg.inv(hh), hy)
        v = np.maximum(yy - fit, 1e-9) / max(n - 2, 1)
        return np.linalg.solve(S, hy), fit / v, S, v

    def split(self, i, f, without=None):
        """Tissue i, slopes learned without fold f and read in fold f: (b, noise of b over both axes, slopes in the fold, v, M, share of the fold). Added for A626
        and A627. Both sides lost the same covariates, so their errors agree a little: cov(b, slopes in the fold) = v M (2 x 2)."""
        learn = self.cells([k for k in range(self.n_folds) if k != f], without)
        read, both = self.cells([f], without), self.cells(None, without)
        b, _, S, v = self.beta(i, learn)
        whole = self.beta(i, both)[2]
        Si = np.linalg.inv(S)
        cell, B, h = self.F[i] * self.n_groups + self.G[i], self.c[i].basis, self.h[i]
        G = lambda k: h[k[cell]].T @ B[k[cell]]                                        # noqa: E731  state x covariates taken out
        M = -Si @ G(learn) @ G(read).T @ np.linalg.inv(whole)
        noise = v * np.trace(Si @ self.hh[i][learn].sum(0) @ Si)
        return b, noise, np.linalg.solve(whole, self.hy[i][read].sum(0)), v, M, self.q[i][read].sum() / self.q[i][both].sum()


def shrink(b, noise, M=None):
    """Slopes shrunk by their noise (0 where the noise explains them); with M: also what the shared covariates add to the product with the slopes of the fold,
    per gene and unit of its variance (Stein)."""
    size = np.maximum(np.sum(b**2, 0), 1e-12)
    clear = size > noise
    r = b * np.where(clear, 1 - noise / size, 0)
    if M is None:
        return r
    return r, np.where(clear, (1 - noise / size) * np.trace(M) + 2 * noise * np.einsum("ag,ab,bg->g", b, M, b) / size**2, 0)


# ---- H624.2: genes made by one cell type, against the body's clock --------------------------------------------------------------------------


def units(P: Panel, least=10):
    """Tissue x cell type with at least `least` own genes: list of (tissue index, cell type, columns in the tissue)."""
    out = []
    for i, t in enumerate(P.names):
        own = P.atlas.own[t].reindex(P.genes[i])
        for k in own.dropna().unique():
            j = np.flatnonzero((own == k).to_numpy())
            if len(j) >= least:
                out.append((i, k, j))
    return out


def score(chi, few=.15, tau=4.0):
    """Evidence that a set holds daily genes, from the chi-squares (2 df) of its genes: mean log likelihood ratio of a mixture, `few` of the genes with a
    rhythm that adds 2 tau to their chi-square on average."""
    return float(np.mean(np.logaddexp(np.log(1 - few), np.log(few / (1 + tau)) + chi / 2 * tau / (1 + tau))))


STAT = {"mean": lambda v: float(np.mean(v)), "few": score}


def link(P: Panel, U, stat="few"):
    """Per unit: evidence that its genes go with the clock."""
    chi = {i: P.beta(i)[1] for i in {u[0] for u in U}}
    return np.array([STAT[stat](chi[i][j]) for i, _, j in U])


def pooled(z, U, P):
    """Per supporting cell type: mean z over organs (tissues of one organ averaged first), and the number of organs."""
    out = {}
    for c in SUPPORT:
        q = pd.Series([z[n] for n, (i, k, _) in enumerate(U) if ONE_NAME.get(k, k) == c], index=[P.organ[i] for i, k, _ in U if ONE_NAME.get(k, k) == c])
        out[c] = q.groupby(level=0).mean().sum() / np.sqrt(max(q.index.nunique(), 1)) if len(q) else np.nan
    return pd.Series(out)


def size(P: Panel, U, cells=None):
    """Per unit, free of noise (different persons): mean squared slope of its genes, squared mean slope over its genes (what they have in common), and the
    mean slope as a complex number."""
    rows, B = [], {}
    for i in {u[0] for u in U}:
        b = P.beta(i, cells)
        Si = np.linalg.inv(b[2])
        k = P.cells() if cells is None else cells
        noise = b[3] * np.trace(Si @ P.hh[i][k].sum(0) @ Si)
        B[i] = b[0], noise, Si
    for i, k, j in U:
        b, noise, Si = B[i]
        a = P.h[i] @ Si                                                                # what each person adds to the mean slope of the unit
        m = P.y[i][:, j].mean(1)[:, None] * a
        keep = np.ones(len(m), bool) if cells is None else cells[P.F[i] * P.n_groups + P.G[i]]
        m = m[keep]
        mean = m.sum(0)
        rows.append(dict(all=float((np.sum(b[:, j] ** 2, 0) - noise[j]).mean()), common=float(mean @ mean - np.sum(m**2)), re=mean[0], im=mean[1]))
    return pd.DataFrame(rows)


# ---- H624.3: how much of a gene's rhythm in organ a is found in organ b, by who makes it ----------------------------------------------------


def overlap(P: Panel, a, b, genes):
    """Chance that two mRNA molecules of a gene, one from each tissue, come from the same cell type."""
    p, q = P.atlas.common[P.names[a]], P.atlas.common[P.names[b]]
    k = p.columns.intersection(q.columns)
    return (p.reindex(genes)[k].to_numpy() * q.reindex(genes)[k].to_numpy()).sum(1) if len(k) else np.zeros(len(genes))


def dense(P: Panel, common) -> list:
    """Shares of all genes of the panel (0 where not in the map), one table per tissue."""
    out = []
    for t in P.names:
        s = common[t]
        q = np.zeros((len(P.all), s.shape[1]), np.float32)
        at = P.all.get_indexer(s.index)
        q[at[at >= 0]] = s.to_numpy(np.float32)[at >= 0]
        out.append(pd.DataFrame(q, columns=s.columns))
    return out


def overlap_rows(t: pd.DataFrame, share: list, where=None):
    """(overlap of a with b, of a with itself) for the rows of `Kept.table` under other shares."""
    o, own, g = np.zeros(len(t)), np.zeros(len(t)), t.gene.to_numpy()
    for (a, b), k in (where or t.groupby(["a", "b"]).indices).items():
        c = share[a].columns.intersection(share[b].columns)
        o[k] = (share[a][c].to_numpy()[g[k]] * share[b][c].to_numpy()[g[k]]).sum(1) if len(c) else 0
        own[k] = (share[a].to_numpy()[g[k]] ** 2).sum(1)
    return o, own


class Kept:
    """For ordered pairs of tissues from different organs: genes daily in a (learned without fold f, chi-square > limit), slope there m = |b_a|^2, and
    n = b_a . b_b, d = b_a . b_a' with b_b, b_a' from the persons of fold f. All pairs of persons differ; the choice of genes costs nothing."""

    def __init__(self, P: Panel, limit=11.6):
        self.P, self.limit = P, limit
        T = range(len(P.names))
        self.pairs = [(a, b) for a in T for b in T if P.organ[a] != P.organ[b]]
        self.O = {}
        for a in T:
            know = P.genes[a].isin(P.atlas.common[P.names[a]].index)
            for b in (b for x, b in self.pairs if x == a):
                g = P.genes[a]
                at = P.genes[b].get_indexer(g)
                ok = know & (at >= 0) & g.isin(P.atlas.common[P.names[b]].index)
                self.O[a, b] = np.flatnonzero(ok), at[ok], overlap(P, a, b, g[ok]).astype(np.float32)

    def table(self, without=None):
        """Per tissue a, gene and tissue b: m, n, d, overlap (rows of all folds)."""
        P, out = self.P, []
        learn, read = {}, {}
        for i in range(len(P.names)):
            for f in range(P.n_folds):
                learn[i, f] = P.beta(i, P.cells([k for k in range(P.n_folds) if k != f], without))
                read[i, f] = P.beta(i, P.cells([f], without))
        scale = {}
        for a in range(len(P.names)):                                                  # size of an organ's programme: turns slopes of different organs into one unit
            num = den = 0.0
            for f in range(P.n_folds):
                b, chi, _, v = learn[a, f]
                j = chi > self.limit
                num += float(np.sum(b[:, j] * read[a, f][0][:, j]))
                den += float(j.sum())
            scale[a] = np.sqrt(max(num / max(den, 1), 1e-9))
        for f in range(P.n_folds):
            for a in range(len(P.names)):
                b, chi, _, v = learn[a, f]
                hit = chi > self.limit
                own = np.sum(b * read[a, f][0], 0)
                self_o = (P.atlas.common[P.names[a]].reindex(P.genes[a]) ** 2).sum(1).to_numpy()
                for bb in (y for x, y in self.pairs if x == a):
                    i, at, o = self.O[a, bb]
                    k = hit[i]
                    i, at, o = i[k], at[k], o[k]
                    r = read[bb, f]
                    n = np.sum(b[:, i] * r[0][:, at], 0) / (scale[a] * scale[bb])
                    out.append(pd.DataFrame(dict(a=a, b=bb, fold=f, gene=P.pos[a][i], m=np.sum(b[:, i] ** 2, 0) / scale[a] ** 2, chi=chi[i], n=n, d=own[i] / scale[a] ** 2, o=o, o_self=self_o[i], var=r[3][at] * np.trace(np.linalg.inv(r[2])) / scale[bb] ** 2)))
        return pd.concat(out, ignore_index=True)


def split(t: pd.DataFrame, rounds=30):
    """Share kept = pair + gene + C x (O - mean): weighted least squares of n on m x kappa (what the learned slope is worth where it was learned), effects of
    ordered pair and of gene in a. Returns C, share kept at no overlap, at full overlap, and the parts gene / cell type / organ."""
    u = t.drop_duplicates(["a", "fold", "gene"])                                       # learned slopes are too large where the evidence is thin: d = m (1 - A / chi)
    A = u.groupby("a").apply(lambda q: float(np.clip(((q.m - q.d) / q.chi).sum() / (q.m / q.chi**2).sum(), 0, 11)), include_groups=False)
    x = t.m.to_numpy() * (1 - t.a.map(A).to_numpy() / t.chi.to_numpy())
    w = 1 / (t["var"].to_numpy() * t.m.to_numpy())                                     # variance of b_a . b_b given b_a
    y, o = t.n.to_numpy(), t.o.to_numpy(float)
    pair, gene = pd.factorize(t.a * 1000 + t.b)[0], pd.factorize(t.a.astype(str) + "|" + t.gene.astype(str))[0]
    W = w * x * x                                                                      # regression of y / x with weight W
    r, z = y / x, o.copy()

    def clean(v):
        v = v.copy()
        for _ in range(rounds):
            for g in (gene, pair):
                s = np.bincount(g, W * v) / np.bincount(g, W)
                v -= s[g]
        return v

    rr, zz = clean(r), clean(z)
    c = float(np.sum(W * zz * rr) / np.sum(W * zz * zz))
    kept = float(np.sum(W * r) / np.sum(W))
    mean_o = float(np.sum(W * o) / np.sum(W))
    at0 = kept - c * mean_o
    self_o = float(np.sum(W * t.o_self.to_numpy()) / np.sum(W))
    return dict(C=c, kept=kept, mean_overlap=mean_o, gene=at0, at_full=at0 + c, cell_type=c * self_o, organ=1 - at0 - c * self_o, spread_o=float(np.sqrt(np.sum(W * zz * zz) / np.sum(W))), rows=len(t))


def shrunk(t):
    """|b_a|^2 as learned -> what it is worth in other persons: learned slopes are too large where the evidence is thin, d = m (1 - A / chi), A per tissue."""
    u = t.drop_duplicates(["a", "fold", "gene"])
    A = u.groupby("a").apply(lambda q: float(np.clip(((q.m - q.d) / q.chi).sum() / (q.m / q.chi**2).sum(), 0, 11)), include_groups=False)
    return t.m.to_numpy() * (1 - t.a.map(A).to_numpy() / t.chi.to_numpy())


TAU = .5                                                                              # spread of the true shares between genes (`design624.py`)


def ratios(t: pd.DataFrame, tau=TAU, rescale=True, least=1e-3):
    """Rows with evidence, share r of the rhythm in a that is found in b, its weight 1 / (noise + tau): a few strong genes do not decide. `rescale`: size of
    the tissues' programmes such that a in b and b in a agree."""
    x = shrunk(t)
    k = x > least * np.median(x)
    t, x = t[k], x[k]
    r, noise = t.n.to_numpy() / x, t["var"].to_numpy() * t.m.to_numpy() / x**2
    if rescale:
        a, b = t.a.to_numpy(), t.b.to_numpy()
        T = max(a.max(), b.max()) + 1
        s, W, num, den = np.ones(T), 1 / (noise + tau + 1e-3), np.zeros((T, T)), np.zeros((T, T))
        np.add.at(num, (a, b), W * r), np.add.at(den, (a, b), W)
        both = (den > 0) & (den.T > 0)
        q = np.where(both, num / np.maximum(den, 1e-9), 0)
        w = np.where(both, 2 / (1 / np.maximum(den, 1e-9) + 1 / np.maximum(den.T, 1e-9)), 0)
        for _ in range(200):
            old = s.copy()
            for i in range(T):
                j = both[i]
                if j.any():
                    up, down = np.sum(w[i, j] * np.maximum(q[j, i], 0) * s[j]), np.sum(w[i, j] * np.maximum(q[i, j], 0) / s[j])
                    s[i] = np.sqrt(np.clip(up / max(down, 1e-9), .05, 20))
            s /= np.exp(np.log(s).mean())
            if np.max(np.abs(np.log(s / old))) < 1e-4:
                break
        f = s[a] / s[b]
        r, noise = r * f, noise * f * f
    return t, r, 1 / (noise + tau + 1e-3)


def components(t: pd.DataFrame, tau=TAU, rescale=True, rounds=25, second=None):
    """Rhythm of a gene that one kind of cell makes = part of the gene G (whoever makes it) + part of the cell type C (wherever it sits) + part of cell type
    and organ R; G + C + R = 1. In an organ where the shares are p, b = sum_k p_k (...), so the share of the rhythm in a found in b is
    (G + C x overlap) / (G + (1 - G) x overlap of a with itself). C from the changes of overlap within gene (in a) and within pair of tissues, G from the level.
    Errors `*_se_genes`: from genes (sandwich, all rows of a gene together); the persons' error comes on top (`power624.parts`).
    `second`: name of the column with the overlap from other atlases; it then serves as instrument, which takes the error of the map out of C."""
    t, r, W = ratios(t, tau, rescale)
    a, b, o, own = t.a.to_numpy(), t.b.to_numpy(), t.o.to_numpy(float), t.o_self.to_numpy(float)
    pair, gene = pd.factorize(a * 1000 + b)[0], pd.factorize(a * 1000000 + t.gene.to_numpy())[0]

    def clean(v):
        v = v.copy()
        for _ in range(rounds):
            for g in (gene, pair):
                v -= (np.bincount(g, W * v) / np.bincount(g, W))[g]
        return v

    rr, G = clean(r), .3
    for _ in range(8):
        size = G + (1 - G) * own
        z = clean(o / size)
        i = z if second is None else clean(t[second].to_numpy(float) / size)
        C = float(np.sum(W * i * rr) / np.sum(W * i * z))
        V = W / size**2
        level = r * size - C * o
        new = float(np.clip(np.sum(V * level) / np.sum(V), 0, 1))
        if abs(new - G) < 1e-4:
            break
        G = new
    who = pd.factorize(t.gene.to_numpy())[0]
    eC = np.bincount(who, W * i * (rr - C * z)) / np.sum(W * i * z)
    eG = np.bincount(who, V * (level - G)) / np.sum(V) - eC * np.sum(V * o) / np.sum(V)
    return dict(C=C, G=G, R=1 - G - C, C_se_genes=float(np.sqrt(np.sum(eC**2))), G_se_genes=float(np.sqrt(np.sum(eG**2))), R_se_genes=float(np.sqrt(np.sum((eC + eG) ** 2))),
                kept=float(np.sum(W * r) / np.sum(W)), mean_overlap=float(np.sum(W * o) / np.sum(W)), rows=len(t), genes=int(who.max() + 1))


# ---- H624.1: whole skin as the sum of its layers ---------------------------------------------------------------------------------------------


EPIDERMIS = ["keratinocyte", "melanocyte"]


def mixture(b, v, p, e, d, ve, vd):
    """Whole skin b = right x (p epidermis + (1 - p) dermis) + swapped x ((1 - p) epidermis + p dermis), genes weighted by 1 / v (v: variance of b), noise of
    the layers' slopes (ve, vd: variance over both axes) taken out of the equations. Returns (right, swapped). b, e, d: 2 x genes."""
    w, q = 1 / v, 2 * p - 1
    s, r = e + d, q * (e - d)                                                          # b = (right + swapped) / 2 s + (right - swapped) / 2 r
    M = np.array([[np.sum(w * (np.sum(s * s, 0) - ve - vd)), np.sum(w * (np.sum(s * r, 0) - q * (ve - vd)))], [0, np.sum(w * (np.sum(r * r, 0) - q * q * (ve + vd)))]])
    M[1, 0] = M[0, 1]
    x = np.linalg.solve(M, [np.sum(w * b * s), np.sum(w * b * r)])
    return float(x[0] + x[1]), float(x[0] - x[1])


class Layers:
    """Living skin taken apart (GSE205155), hours known: slopes of every gene in epidermis and dermis per unit of the layer's own clock state, from all
    volunteers or without some of them; every layer in units of the size of its own programme."""

    def __init__(self, study="gse205155"):
        T = self.wu() if study == "wu" else {t.name.split("|")[0].split("_")[1]: t for t in X.human([s for s in X.LIVING if "gse205155" in s[0]], "living")}
        self.c = {}
        for k, n in (("e", "epidermis"), ("d", "dermis")):
            t = T[n]
            Y = t.Y.copy()
            Y.columns = [canonical(c) for c in Y.columns]
            self.c[k] = L.Context(L.Tissue(t.name, t.organ, t.person, Y.loc[:, ~Y.columns.duplicated()], t.states, t.design, 0, t.info), None)
        self.genes = self.c["e"].genes.intersection(self.c["d"].genes)
        self.people = sorted(set(self.c["e"].person) | set(self.c["d"].person))

    @staticmethod
    def wu():
        """Wu 2020: epidermis (laser capture) and dermis of the forearm, 20 men at 0, 6, 12 and 18 h, arrays."""
        sys.path.append(str(HERE.parents[2] / "A487_lesion_outputs/scripts"))
        import wu_outputs as WU
        sym, out = WU.platform(), {}
        for gse, layer in (("GSE139301", "epidermis"), ("GSE139300", "dermis")):
            x, m = WU.read(gse)
            x = x.loc[x.index.isin(sym.index)]
            g = sym.reindex(x.index)
            best = x.mean(1).groupby(g).idxmax()
            y = x.loc[best.to_numpy()].T
            y.columns = best.index
            who = m.subject.astype(str).to_numpy()
            out[layer] = X.timed(f"wu_{layer}", C.Expression.from_log2(y), m.hour.to_numpy(float), who, "skin", "living", labels=who)
        return out

    def slopes(self, without=()):
        out = []
        for k in "ed":
            c = self.c[k]
            j, g = ~np.isin(c.person, list(without)), c.genes.get_indexer(self.genes)
            h, y = c.h[0][j], c.y[j][:, g].astype(float)
            S, raw = h.T @ h - c.q[j].sum() * c.noise[0], np.linalg.inv(h.T @ h)
            hy = h.T @ y
            fit = np.einsum("ag,ab,bg->g", hy, raw, hy)
            v = np.maximum((y**2).sum(0) - fit, 1e-9) / (j.sum() - c.basis.shape[1] - 2)
            Si = np.linalg.inv(S)
            b, vb = Si @ hy, v * np.trace(Si @ (h.T @ h) @ Si)
            size = np.sqrt(max(float(np.sum((np.sum(b**2, 0) - vb) / vb) / np.sum(1 / vb)), 1e-9))
            out += [b / size, vb / size**2]
        e, ve, d, vd = out
        return e, d, ve, vd


def skin_share(A: Atlas, tissue, genes):
    s = A.share[tissue].reindex(genes)
    return s[[k for k in EPIDERMIS if k in s]].sum(1).where(s.notna().any(axis=1))
