"""A631: inside one organ, do the cell types with the stronger clock have the stronger daily genes? Untimed single-cell atlases, cell types compared in the same people.

    A = Atlas(name, k)            expression of every cell type (design taken out), kept to the clock genes, the daily genes of the bulk and as many genes that are not daily
    R = A.read(...)               strength of every cell type's clock and squared slopes of its genes, all per unit of ONE clock state of the person
    slope(...)                    s: size of the daily genes ~ (strength of the clock) ** s, cell types of an atlas against each other (`loud.Slope`)

One unit. A state formed from a person's other cell types changes its unit with the cell type that is left out; clock and genes of that cell type would then move
together with no link behind it. So the state is a factor score: x_j = z_j H + error in every cell type j; h_i = sum_j z_j* x_j / v_j over sum_j |z_j|^2 / v_j, j other
than i, is H plus an error whatever i is. Slopes on H: S^-1 h_i'y, with S = sum of squares of H in the donors of i, from the score of ALL cell types without its error
(one number for all i), so that an error of S does not tell cell types apart.
Floor. What a person's cell types share beside the clock (quality of the sample) reaches the state and the genes. Genes of the same level that are daily nowhere in the bulk show
how much: their mean squared slope in a cell type is the floor above which its daily genes are read ("excess", the main reading; "daily": above their own error only).
Leaking RNA. A gene counts in a cell type only if its level there is at least `LEVEL` of the highest in the atlas.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "scouts_2026-12-28/scripts")]
import cells_inside_organs as F  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync._core.controls import pseudo_clock_genes  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

S, Q, OUT = F.S, F.Q, HERE.parents[1] / "output"
MADE = EXP / "A624_makers/output/daily_genes_by_maker.csv"
CLEAR = pd.read_csv(EXP / "scouts_2026-12-28/output/cell_types.csv").query("clear")   # fixed before: clock >= 3 errors and >= 1/4 of the strongest of the atlas
ATLASES = list(CLEAR.atlas.unique())
BULK = dict(brain="Brain - ", breast="Breast", heart="Heart", liver="Liver", lung="Lung")   # tissues of the bulk that are the atlas' organ (eye, optic nerve, ileum: none)
LEVEL, WIDE, LEAST = np.log(.25), 3, 15                                                # share of the highest level; tissues in which a gene is daily; donors


def daily_genes(name):
    """(daily in the bulk of this organ or in at least WIDE tissues, daily nowhere is everything outside the second set)."""
    t = pd.read_csv(MADE)
    n = t.groupby("gene").tissue.nunique()
    here = BULK.get(name.split("_")[0])
    return set(n.index[n >= WIDE]) | (set(t.gene[t.tissue.str.startswith(here)]) if here else set()), set(n.index)


class Atlas:
    def __init__(self, name, k, sets=0):
        """`sets`: this many sets of genes in place of the clock, matched in level, are kept too."""
        self.name, rng = name, np.random.default_rng([631, k])
        t = F.table(name)
        t = t[(t.n_cells >= S.MIN_CELLS) & (t.depth >= S.MIN_DEPTH) & (t.cell != "erythroid cell")]
        genes, units = [c for c in t.columns if c not in S.META], {}
        for cell, q in t.groupby("cell"):
            q = q[q.stratum.map(q.stratum.value_counts()) >= 3].drop_duplicates("donor")
            if len(q) < LEAST:
                continue
            E = C.Expression.from_counts(q[genes].reset_index(drop=True), q.depth.to_numpy(float), min_cpm=5)
            if len(C.restrict(C.CLOCK, set(E.counts.index[E.counts >= 3])).genes) < 10:
                continue
            B = L.basis(np.c_[np.ones(len(q)), S.design(q)])
            y = E.y.to_numpy(float).copy()
            y -= B @ (B.T @ y)
            use = ~E.y.columns.isin(list(C.EXCLUDED))
            axes = L.main_axes(y[:, use], min(S.AXES, len(q) // 8))[0]
            units[cell] = dict(cell=cell.split(":")[-1], donor=q.donor.to_numpy(), stratum=q.stratum.to_numpy(), y=pd.DataFrame(y, columns=E.y.columns), level=E.level, counts=E.counts, B=B,
                               axes=axes, depth=float(np.median(np.log(q.depth))), n_cells=float(np.median(np.log(q.n_cells))))
        self.u = list(units.values())
        clear = set(CLEAR.cell[CLEAR.atlas == name])
        self.clear = np.array([u["cell"] in clear for u in self.u])
        level = pd.DataFrame({i: u["level"] for i, u in enumerate(self.u) if self.clear[i]})
        self.level = level.sub(level.max(1), axis=0)                                   # against the highest of the atlas
        two = (self.level >= LEVEL).sum(1) >= 2
        pool = level.index[two & ~level.index.isin(list(C.EXCLUDED))]
        daily, any_ = daily_genes(name)
        self.daily = [g for g in pool if g in daily]
        other, m = sorted(set(pool) - any_), level.mean(1)
        rest = m[other].sort_values()                                                  # as many that are daily nowhere, nearest in level, each used once
        free, pick = np.ones(len(rest), bool), []
        for g in rng.permutation(self.daily):
            if not free.any():
                break
            j = np.flatnonzero(free)
            j = j[np.argmin(np.abs(rest.to_numpy()[j] - m[g]))]
            free[j] = False
            pick.append(rest.index[j])
        self.other = pick
        mean = pd.concat([u["level"] for u in self.u], axis=1).dropna().mean(1)
        self.sets = [C.Waveform(tuple(s), C.CLOCK.amp, C.CLOCK.psi, name="set") for s in pseudo_clock_genes(mean, sets, np.random.default_rng([6310, k]), genes=C.CLOCK.genes)] if sets else []
        keep = set(self.daily) | set(self.other) | set(C.CLOCK.genes) | {g for w in self.sets for g in w.genes}
        for u in self.u:
            u["y"] = u["y"].loc[:, u["y"].columns.isin(keep)]
        self.donors = pd.Index(sorted({d for u in self.u for d in u["donor"]}))
        for u in self.u:
            u["at"] = self.donors.get_indexer(u["donor"])

    # ---- the person's clock state ---------------------------------------------------------------------------------------------------------

    def states(self, w=C.CLOCK, plant=None):
        """x: cell types x donors, complex, nan where missing, own state of each cell type."""
        x = np.full((len(self.u), len(self.donors)), np.nan, complex)
        for i, u in enumerate(self.u):
            c = C.restrict(w, set(u["counts"].index[u["counts"] >= 3]) & set(u["y"].columns))
            if len(c.genes) < 10:
                continue
            y = u["y"][list(c.genes)]
            x[i, u["at"]] = C._set_terms(C.Expression(y if plant is None else y + plant(i, c), None, u["counts"]), c, np.zeros(len(y)))[0]
        return x

    @staticmethod
    def factor(x, rounds=60):
        """(loadings z, error variances v) of x_i = z_i H + e_i, mean |H|^2 = 1; EM with missing values."""
        ok = np.isfinite(x)
        X, n = np.where(ok, x, 0), np.maximum(ok.sum(1), 1)
        var = (np.abs(X) ** 2).sum(1) / n
        read = var > 0
        z, v = np.sqrt(.5 * var) + 0j, np.where(read, .5 * var, 1)
        for _ in range(rounds):
            p = 1 / (1 + (ok * (np.abs(z) ** 2 / v)[:, None]).sum(0))                  # variance of H given a person's cell types
            H = p * (X * (np.conj(z) / v)[:, None]).sum(0)
            P = np.abs(H) ** 2 + p
            z = (X * np.conj(H)).sum(1) / np.maximum((ok * P).sum(1), 1e-9)
            v = np.maximum(((np.abs(X - z[:, None] * H) ** 2 + ok * np.abs(z[:, None]) ** 2 * p).sum(1)) / n, .02 * var + 1e-12)
        return z, v

    def scores(self, x, z, v):
        """(h: cell types x donors, each without the cell type itself; score of all; its error per axis); nan with fewer than 2 other cell types."""
        ok = np.isfinite(x)
        w = ok * (np.abs(z) ** 2 / v)[:, None]
        t = np.where(ok, x, 0) * (np.conj(z) / v)[:, None]
        n = ok & (w > 0)
        h = np.where(n.sum(0) - n >= 2, (t.sum(0) - t) / np.maximum(w.sum(0) - w, 1e-9), np.nan)
        return h, np.where(n.sum(0) >= 2, t.sum(0) / np.maximum(w.sum(0), 1e-9), np.nan), .5 / np.maximum(w.sum(0), 1e-9)

    def read(self, w=C.CLOCK, plant=None, order=None, genes=None):
        """dict: strength (log), its error (relative), B2 and V {set of genes: genes x clear cell types: squared slope, error per axis}. `plant(i, wave or list of genes)`:
        added to the expression. `order`: donors whose states are read in place of the donors' own."""
        genes = dict(daily=self.daily, other=self.other) if genes is None else genes
        x = self.states(w, plant)
        z, v = self.factor(x)
        h, every, noise = self.scores(x, z, v)
        out = dict(strength=[], error=[], z=z, B2={k: np.full((len(g), self.clear.sum()), np.nan) for k, g in genes.items()}, V={k: np.full((len(g), self.clear.sum()), np.nan) for k, g in genes.items()})
        for c, i in enumerate(np.flatnonzero(self.clear)):
            u = self.u[i]
            at = u["at"] if order is None else order[u["at"]]
            a, b = h[i, at], every[at]
            ok = np.isfinite(a) & np.isfinite(b)
            B = np.linalg.qr(np.c_[u["B"], u["axes"]][ok])[0]
            free = np.clip(1 - np.sum(B**2, 1), .05, 1)
            a, b = (L.two(k[ok]) for k in (a, b))
            a, b = (k - B @ (B.T @ k) for k in (a, b))
            H = b.T @ b
            e, W = np.linalg.eigh(H - np.eye(2) * (free * noise[at][ok]).sum())
            inv = (W / np.maximum(e, .05 * np.trace(H))) @ W.T
            raw, df = a.T @ a, ok.sum() - B.shape[1] - 2

            def fit(names, wave=None):
                y = u["y"][names].to_numpy(float) + (0 if plant is None else plant(i, wave if wave is not None else names))      # noqa: B023
                y = y[ok]                                                              # noqa: B023
                y = y - B @ (B.T @ y)                                                  # noqa: B023
                k = a.T @ y                                                            # noqa: B023
                r = np.maximum((y**2).sum(0) - np.einsum("ag,ab,bg->g", k, np.linalg.inv(raw), k), 1e-9) / df      # noqa: B023
                return inv @ k, r * np.trace(inv @ raw @ inv) / 2, r                    # noqa: B023
            wave = C.restrict(w, set(u["y"].columns))
            b, vb, r = fit(list(wave.genes), wave)
            X, k = (wave.X - wave.X.mean(0)).T, 1 / np.maximum(r, np.quantile(r, .25))
            M, n = (b * k) @ X.T, np.sum(X**2 * k)
            s, se = abs(complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1])) / n, np.sqrt(2 * np.sum(vb * k**2 * np.sum(X**2, 0)) / 2) / n
            out["strength"].append(.5 * np.log(max(s**2 - 2 * se**2, (.3 * s) ** 2, 1e-8)))
            out["error"].append(min(se / max(s, 1e-4), 1.5))
            for g, names in genes.items():
                here = (self.level[i].reindex(names) >= LEVEL).to_numpy() & np.isin(names, u["y"].columns)
                some = [n for n, y in zip(names, here) if y]
                if len(some) >= 10:
                    b, vb, _ = fit(some)
                    out["B2"][g][here, c], out["V"][g][here, c] = (b**2).sum(0), vb
        out["strength"], out["error"] = np.array(out["strength"]), np.array(out["error"])
        if "other" in genes:                                                           # what genes without a day show in the same cell type is the floor of the daily genes
            with np.errstate(invalid="ignore"):
                out["floor"] = np.nan_to_num(np.nanmean(out["B2"]["other"], 0) / (2 * np.nanmean(out["V"]["other"], 0)), nan=1.0)
            out["B2"]["excess"], out["V"]["excess"] = out["B2"]["daily"], out["V"]["daily"] * np.maximum(out["floor"], 1)
        return out

    def cells(self):
        return [u["cell"] for u, k in zip(self.u, self.clear) if k]


def size(R, g, rounds=100, keep=None):
    B2, V = R["B2"][g], R["V"][g]
    two = np.isfinite(B2).sum(1) >= 2
    if keep is not None:
        two &= keep
    c = np.full((B2.shape[1], len(Q.U)), np.nan)
    has = np.isfinite(B2[two]).sum(0) >= 10
    if has.sum() >= 2:
        c[has] = Q.curves(B2[two][:, has], V[two][:, has], np.arange(has.sum()), rounds=rounds)[0]
    return c


def families(names, atlases, draws, rng):
    """Exchanges of the strengths, families of cell exchanged alike in all atlases; {atlas: draws + 1 x cell types}."""
    U = {n: [dict(atlas=n, cell=c) for c in names[n]] for n in atlases}
    keys = {F.family(n, u["cell"]): rng.random(draws + 1) for n in atlases for u in U[n]}
    return {n: F.exchanges(U[n], keys) for n in atlases}


def slope(blocks, perm, tau=Q.TAU["between"]):
    """blocks {atlas: (strength calibrated, curves)}: one s for all atlases."""
    T = None
    for n, (x, c) in blocks.items():
        t = Q.Slope([(x, [c], tau)], perm[n])
        if np.ndim(t.T):
            T = t if T is None else T + t
    return T
