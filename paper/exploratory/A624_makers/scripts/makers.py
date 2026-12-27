"""A624: which cell types make the mRNA of every gene of an organ.

    M = Map(organ)                      # all atlases of the organ merged
    M.level     genes x cell types      CPM inside the cell type, without the RNA that leaks between droplets
    M.weight    tissue x cell types     share of the bulk tissue's mRNA that the cell type gives (GTEx, sudden deaths)
    M.share(t)  genes x cell types      share of the gene's mRNA in tissue t made by the cell type: weight x level, summing to 1

Three steps.
1. Ambient RNA. Every droplet holds a little of the RNA of all cells of the sample. In a cell type, the genes that it does not make stand at one common
   fraction c of the atlas' mean profile: c = the 2nd percentile of level / mean profile over expressed genes; c x profile is taken away.
2. Merge. Atlases differ by gene (nuclei or cells, chemistry), much the same in all cell types: log level = cell type + atlas, fitted gene by gene, so
   that a cell type missing from one atlas can be taken from another.
3. Weights. The bulk is the weighted sum of the cell types. Weights that give back the bulk level of the cell types' markers (robust, log scale); what bulk
   libraries catch better or worse than single cells (length) is learned, gene by gene, in the other organs.

No clock state, no rhythm and no hour is read here.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

import atlases as A  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common.paths import DATA  # noqa: E402

LOW, FLOOR = 20.0, 0.5                                                                # CPM: genes that tell the ambient fraction; added before logs


def ambient(L: pd.DataFrame, molecules: pd.Series, low=LOW, q=.02, most=.5):
    """(levels without ambient RNA, fraction of ambient RNA per cell type)."""
    S = L @ (molecules / molecules.sum())
    use = S >= low
    c = (L[use].div(S[use], axis=0)).quantile(q).clip(0, most)
    return ((L - np.outer(S, c)) / (1 - c)).clip(lower=0), c


def merge(tables: dict, reliability: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """log(level + floor) = cell type + atlas, gene by gene, weighted least squares. Returns (CPM, atlas effects)."""
    genes = sorted(set().union(*[t.index for t in tables.values()]))
    cells = sorted(set().union(*[t.columns for t in tables.values()]))
    a = list(tables)
    Y, W = np.zeros((len(genes), len(a), len(cells))), np.zeros((len(genes), len(a), len(cells)))
    for i, n in enumerate(a):
        t = tables[n].reindex(genes)
        there = (t.sum(1) > 0).to_numpy()                                              # a gene that an atlas never counts is not measured there
        for j, k in enumerate(cells):
            if k in t:
                Y[:, i, j], W[:, i, j] = np.log(t[k].fillna(0).to_numpy() + FLOOR), there * reliability[n][k]
    b = np.zeros((len(genes), len(a)))
    for _ in range(100):
        m = (W * (Y - b[:, :, None])).sum(1) / np.maximum(W.sum(1), 1e-12)
        new = (W * (Y - m[:, None])).sum(2) / np.maximum(W.sum(2), 1e-12)
        new -= (new * (W.sum(2) > 0)).sum(1, keepdims=True) / np.maximum((W.sum(2) > 0).sum(1, keepdims=True), 1)
        if np.max(np.abs(new - b)) < 1e-4:
            b = new
            break
        b = new
    level = np.maximum(np.exp(m) - FLOOR, 0) * (W.sum(1) > 0)
    return pd.DataFrame(level, index=genes, columns=cells), pd.DataFrame(b, index=genes, columns=a)


def bulk(tissue, donors=None) -> pd.Series:
    """Mean natural-log level (CPM) of a GTEx tissue over donors (default: sudden deaths). Open expression data; no hour is read."""
    y = pd.read_parquet(DATA / "a612_cache/gtex" / f"{tissue.replace(' ', '_').replace('/', '_')}.parquet").drop(columns="#depth")
    y = y if donors is None else y[y.index.isin(donors)]
    y.columns = [canonical(c) for c in y.columns]
    return y.loc[:, ~y.columns.duplicated()].mean(0) + np.log(1e6)


SKIP = r"^(MT-|MTRNR|MTATP|MTND|MTCO|RPL|RPS|RN7S|MALAT1|NEAT1|XIST|HBA|HBB|HBD|SNOR|MIR|IGH[AGMDEV]|IGK|IGL)"


def markers(level: pd.DataFrame, n=100, fold=5.0, low=10.0) -> dict:
    """Per cell type: up to `n` genes with at least `low` CPM there and `fold` times less in every other cell type (3 times where fewer than 15 are found)."""
    L, out = level[~level.index.str.match(SKIP)], {}
    for k in L:
        r = L[k] / (L.drop(columns=k).max(1) + 1)
        for f in (fold, 3.0):
            g = r[(r >= f) & (L[k] >= low)].sort_values(ascending=False).index[:n]
            if len(g) >= 15:
                break
        out[k] = g
    return out


def weights(level: pd.DataFrame, target: pd.Series, bias: pd.Series | None = None):
    """(weights of the cell types summing to 1; residual of every gene: bulk over prediction, natural log; markers used per cell type).
    Weights that give back the bulk level of the markers, every cell type counting alike (robust, log scale)."""
    b = pd.Series(0.0, index=target.index) if bias is None else bias.reindex(target.index).fillna(0)
    mk = {k: g.intersection(target.index) for k, g in markers(level).items()}
    y, cells = target - b, list(level.columns)
    g = np.concatenate([mk[k] for k in cells])
    w = np.sqrt(np.concatenate([np.full(len(mk[k]), 1 / max(len(mk[k]), 10)) for k in cells]))
    L, t = level.loc[g].to_numpy(), y[g].to_numpy()
    start = np.array([np.median(y[mk[k]] - np.log(level.loc[mk[k], k])) if len(mk[k]) else -6.0 for k in cells])
    pred = lambda th, L: np.log(L @ np.exp(th) + .05)                                  # noqa: E731
    fit = least_squares(lambda th: np.r_[w * (pred(th, L) - t), .1 * (th - start)], start, loss="soft_l1", f_scale=.2)
    f = np.exp(fit.x)
    use = level.index[(level.max(1) >= 3) & ~level.index.str.match(SKIP)].intersection(target.index)
    r = pd.Series(y[use].to_numpy() - pred(fit.x, level.loc[use].to_numpy()), index=use)
    return pd.Series(f / f.sum(), index=cells), r - r.median(), pd.Series({k: len(v) for k, v in mk.items()})


class Map:
    """Makers of an organ's genes. `use`: atlases (default all on disk); `only`: atlas -> donors."""

    def __init__(self, organ, use=None, only=None, correct=True):
        self.organ, tables, rel, info, self.ambient = organ, {}, {}, [], {}
        for a in use or A.there(organ):
            L, i = A.levels(organ, a, None if only is None else only[a])
            i = i[i.cell != "erythroid cell"].set_index("cell")                        # blood in the vessels, too few cells to be read
            L = L[i.index]
            if correct:
                L, self.ambient[a] = ambient(L, i.molecules)
            tables[a], rel[a] = L, i.molecules / (i.molecules + 1e6) * np.minimum(i.donors, 5)
            info.append(i.reset_index())
        self.info, self.atlases, self.tables = pd.concat(info, ignore_index=True), list(tables), tables
        self.level, self.effect = merge(tables, rel)
        self.weight, self.residual, self.n_markers = {}, {}, {}

    def fit(self, tissue, bias=None, donors=None):
        self.weight[tissue], self.residual[tissue], self.n_markers[tissue] = weights(self.level, bulk(tissue, donors), bias)
        return self

    def share(self, tissue):
        p = self.level * self.weight[tissue]
        return p.div(p.sum(1).where(lambda v: v > 0), axis=0)


def bias(residuals: dict, without: str) -> pd.Series:
    """What the bulk catches better or worse than single cells, gene by gene: median residual of the other organs, shrunk with their number."""
    R = pd.concat([r.rename(k) for k, r in residuals.items() if k[0] != without], axis=1)
    organs = pd.DataFrame({o: R[[c for c in R if c[0] == o]].mean(axis=1) for o in {c[0] for c in R}})
    n = organs.notna().sum(1)
    return organs.median(axis=1) * n / (n + 1)


def maps(organs=None, donors=None, rounds=2, use=None, **kw) -> dict:
    """Maps of all organs with the weights of their GTEx tissues. `use`: organ -> atlases (default all)."""
    M = {o: Map(o, use=(use or {}).get(o), **kw) for o in organs or A.ORGANS if len(A.there(o))}
    b = {o: None for o in M}
    for _ in range(rounds):
        for o, m in M.items():
            for t in A.ORGANS[o]["gtex"]:
                m.fit(t, b[o], donors)
        res = {(o, t): (m.residual[t] + (0 if b[o] is None else b[o].reindex(m.residual[t].index).fillna(0))) for o, m in M.items() for t in m.residual}
        b = {o: bias(res, o) for o in M}
    return M
