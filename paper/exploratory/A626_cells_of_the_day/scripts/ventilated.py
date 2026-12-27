"""A626, nuclei of ventilated donors whose clock is known: GTEx single nuclei (Eraslan et al. 2022), eight tissues of 16 donors, 12 of them in the bulk data of GTEx,
all 12 on a ventilator (open Hardy scale 0). Clock state: read in the bulk of the donor's OTHER organs, as for every intensive care donor of A612.

    N = Nuclei(B)            B: `reference.Bulk` of the donors to compare with, without these 12
    N.T(order)               evidence: sum over tissues, cell types and genes of w r . (y h'), donors exchanged by `order`
    N.full                   T on average if the genes keep the whole programme of B
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import link as K  # noqa: E402
import reference as R  # noqa: E402
import atlases as AT  # noqa: E402
import contexts as X  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common.paths import DATA  # noqa: E402

FILE = DATA / "atlas_wg/gtex_eraslan/pseudobulk.h5ad"
TISSUE = {"prostate gland": ("prostate", "Prostate"), "anterior wall of left ventricle": ("heart", "Heart - Left Ventricle"), "mucosa": ("gullet mucosa", "Esophagus - Mucosa"), "gastrocnemius": ("muscle", "Muscle - Skeletal"),
          "esophagus muscularis mucosa": ("gut wall", "Esophagus - Muscularis"), "lingula of left lung": ("lung", "Lung"), "skin of leg": ("skin", "Skin - Sun Exposed (Lower leg)"), "breast": ("breast", "Breast - Mammary Tissue")}


def donors():
    import anndata as ad
    a = ad.read_h5ad(FILE, backed="r")
    d = sorted(a.obs.donor_id.astype(str).unique())
    a.file.close()
    return d


def table(min_cells=20, min_depth=5e4):
    """donor x tissue x cell type counts."""
    import anndata as ad
    a = ad.read_h5ad(FILE)
    o = a.obs.reset_index(drop=True)
    x = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    names = a.var["feature_name"].astype(str) if "feature_name" in a.var else pd.Series(a.var_names.astype(str))
    G = pd.DataFrame(x, columns=[canonical(v) for v in names])
    G = G.T.groupby(level=0).sum().T
    organ = o.tissue.astype(str).map(lambda t: TISSUE[t][0])
    cell = pd.concat([AT.cell_type(o.cell_type.astype(str)[organ == q], q) for q in organ.unique()]).reindex(o.index)
    m = pd.DataFrame(dict(donor=o.donor_id.astype(str), organ=organ, tissue=o.tissue.astype(str).map(lambda t: TISSUE[t][1]), cell=cell, n=o.n_cells.to_numpy(float), depth=o.depth.to_numpy(float)))
    k = m.cell.notna()
    m, G = m[k], G[k]
    key = m.groupby(["donor", "tissue", "cell"]).ngroup()
    M = m.assign(key=key).groupby("key").agg(donor=("donor", "first"), organ=("organ", "first"), tissue=("tissue", "first"), cell=("cell", "first"), n=("n", "sum"), depth=("depth", "sum"))
    G = G.groupby(key).sum()
    ok = (M.n >= min_cells) & (M.depth >= min_depth)
    return M[ok].reset_index(drop=True), G[ok].reset_index(drop=True)


class Nuclei:
    def __init__(self, B, body, kind="body", low=K.MAIN, least=K.LEAST):
        """`body`: `contexts.Body` of the donors' manner of death."""
        M, G = table()
        M = M[M.donor.isin(set(body.m.donor)) & M.organ.isin(B.organs)]
        who = sorted(M.donor.unique())
        self.blocks, h = [], {}
        for t in M.tissue.unique():
            z, _ = body.outside(t)
            for d in who:
                h.setdefault(d, []).append(z.get(d, np.nan))
        self.who = np.array(who)
        self.h = np.array([np.nanmean(h[d]) for d in who])
        ok = np.isfinite(self.h)
        self.who, self.h = self.who[ok], L.two(self.h[ok])
        share, ref = {o: B.share(o) for o in M.organ.unique()}, {o: B.slopes(o, kind) for o in M.organ.unique()}
        for (t, c), q in M[M.donor.isin(self.who)].groupby(["tissue", "cell"]):
            o = q.organ.iloc[0]
            if len(q) < 3 or c not in share[o]:
                continue
            g = G.loc[q.index]
            cpm = np.median(g.to_numpy() / q.depth.to_numpy()[:, None], 0) * 1e6
            p = share[o][c].reindex(g.columns)
            use = np.flatnonzero((p >= low).to_numpy() & g.columns.isin(ref[o].index) & (cpm >= 5) & ~g.columns.isin(C.EXCLUDED))
            if len(use) < least:
                continue
            genes = g.columns[use]
            n = g.to_numpy(float)[:, use]
            y = np.log(np.maximum(n, .5) / q.depth.to_numpy()[:, None])
            y = y - y.mean(0)
            v = ref[o].reindex(genes)
            r = R.shrink(v[["re", "im"]].to_numpy().T, v["var"].to_numpy())
            noise = .10 + 1 / np.maximum(np.median(n, 0), .5)                          # between persons (log scale) and counts
            f = 0.0
            for gg, rf, bf, tie, part in B.halves(o, kind):
                at = gg.get_indexer(genes)
                f += np.einsum("ag,bg,g->ab", rf[:, at], bf[:, at], 1 / noise) - np.einsum("abg,g->ab", tie[..., at], 1 / noise)
            self.blocks.append(dict(tissue=t, organ=o, cell=c, donor=np.searchsorted(self.who, q.donor.to_numpy()), Q=y @ (r / noise).T, F=f, genes=len(genes)))

    def T(self, order=None):
        h = self.h if order is None else self.h[order]
        out = []
        for b in self.blocks:
            x = h[b["donor"]]
            x = x - x.mean(0)
            out.append(float(np.sum(x * b["Q"])))
        return np.array(out)

    def full(self, order=None):
        h = self.h if order is None else self.h[order]
        out = []
        for b in self.blocks:
            x = h[b["donor"]]
            x = x - x.mean(0)
            out.append(float(np.trace(b["F"] @ (x.T @ x))))
        return np.array(out)


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    ids = donors()
    m = X.meta()
    k = m[m.donor.isin(ids)].drop_duplicates("donor")
    print(len(ids), "donors,", len(k), "in the bulk, Hardy", k.hardy.value_counts().to_dict(), flush=True)
    body = X.Body("icu", m)
    for group in ("sudden", "icu"):
        B = R.Bulk(group, without=ids, meta=m)
        N = Nuclei(B, body)
        rng = np.random.default_rng(626)
        O = [rng.permutation(len(N.who)) for _ in range(4000)]
        T0, F = np.array([N.T(o) for o in O]), np.array([N.full(o) for o in O]).mean(0)
        sd = T0.std(0)
        t = pd.DataFrame(dict(tissue=[b["tissue"] for b in N.blocks], cell=[b["cell"] for b in N.blocks], n=[len(b["donor"]) for b in N.blocks], genes=[b["genes"] for b in N.blocks], expected=F / sd))
        a = np.maximum(F, 0) / sd**2
        print(group, len(N.who), "donors, spread of their clock state", round(float(np.sqrt((N.h - N.h.mean(0)).var(0).sum())), 2), "; expected evidence, all:", round(float((a * F).sum() / (T0 @ a).std()), 2))
        print(t.sort_values("expected", ascending=False).round(2).head(25).to_string(), flush=True)
