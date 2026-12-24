"""Contexts of the gene atlas (`common/gene_link.Context`): GTEx organs by manner of death, clock state read in the donor's OTHER organs.

Hours of death are used in memory only (`hours=True`), never cached or printed. The cache ($SCCC_DATA/a612_cache/gtex) holds open expression data.

    python contexts.py       # fills the cache
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A583_own_or_body/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a583 as G  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common import gtex  # noqa: E402
from common.paths import DATA  # noqa: E402

CACHE = DATA / "a612_cache"
GROUPS = {"sudden": (1, 2), "icu": (0,), "slow": (3, 4)}
AXES, MIN_ORGANS, MIN_N = 10, 4, 30


def meta():
    """One row per sample kept: donor, tissue and covariates. In memory only (hour of death is controlled)."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    o = a.obs.copy()
    a.file.close()
    m = pd.DataFrame(dict(row=np.arange(len(o)), donor=o.subject.astype(str).to_numpy(), tissue=o.tissue.astype(str).to_numpy(), hardy=pd.to_numeric(o.DTHHRDY).to_numpy(), rin=pd.to_numeric(o.rin, errors="coerce").to_numpy(),
                          center=o.center.astype(str).to_numpy(), age=o.age_bracket.astype(str).map(gtex.AGE).to_numpy(float), male=(o.sex.astype(str) == "male").to_numpy(float),
                          ischaemic=pd.to_numeric(o.ischemic_time, errors="coerce").to_numpy(), hour=pd.to_numeric(o.tod, errors="coerce").to_numpy() % 24))
    m = m[~m.tissue.str.startswith("Cells") & m.hardy.isin([0, 1, 2, 3, 4])].drop_duplicates(["donor", "tissue"])
    n = m.groupby("tissue").donor.nunique()
    return m[m.tissue.isin(n.index[n >= 60])].reset_index(drop=True)


def expression(tissue, m=None):
    """Natural-log expression (donors x genes with a median of 5 CPM over all groups), from the cache or the count matrix."""
    f = CACHE / "gtex" / f"{tissue.replace(' ', '_').replace('/', '_')}.parquet"
    if not f.exists():
        import anndata as ad
        a = ad.read_h5ad(gtex.LABELLED, backed="r")
        r = m[m.tissue == tissue]
        x = a.X[np.sort(r.row.to_numpy())]
        x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
        t = pd.DataFrame(x, index=r.sort_values("row").donor.to_numpy(), columns=a.var_names.astype(str))
        a.file.close()
        depth = t.sum(1).to_numpy(float)
        t = t.loc[:, ~t.columns.duplicated(keep=False)]
        X = C.Expression.from_counts(t, depth, min_cpm=5)
        f.parent.mkdir(parents=True, exist_ok=True)
        X.y.assign(**{"#depth": depth}).to_parquet(f)
        X.counts.rename("counts").to_frame().to_parquet(f.with_suffix(".counts.parquet"))
    y = pd.read_parquet(f)
    return y.drop(columns="#depth"), pd.read_parquet(f.with_suffix(".counts.parquet")).counts


def design(r):
    """Covariates of one organ and group: age, sex, ischaemic time, RNA quality, class of death, centre."""
    D = r[["age", "male", "ischaemic", "rin", "hardy"]].astype(float)
    D = D.fillna(D.mean())
    for c, n in r.center.value_counts().items():
        if 5 <= n < len(r):
            D[f"c_{c}"] = (r.center == c).to_numpy(float)
    D = D.loc[:, D.std() > 0]
    return ((D - D.mean()) / D.std()).to_numpy()


class Body:
    """Clock states of every organ of a group of donors, and the state of the body seen from outside one organ."""

    def __init__(self, group, m, genes=C.CLOCK):
        self.group, self.m = group, m[m.hardy.isin(GROUPS[group])]
        self.x, self.rel = {}, {}
        for t, r in self.m.groupby("tissue"):
            if t.startswith(G.SKIP) or len(r) < MIN_N:
                continue
            y, counts = expression(t, m)
            r = r.set_index("donor")
            y = y.loc[r.index]
            w = C.restrict(genes, y.columns)
            q = np.linalg.qr(np.c_[np.ones(len(r)), design(r)])[0]
            z = y[list(w.genes)].to_numpy(float)
            X = C.Expression(pd.DataFrame(z - q @ (q.T @ z), index=r.index, columns=list(w.genes)), None, counts)
            x, s = C._set_terms(X, w, np.zeros(len(r)))
            self.x[t], self.rel[t] = pd.Series(x, index=r.index), float(max(s.mean(), 0) / np.mean(np.abs(x) ** 2))

    def outside(self, tissue, seed=0):
        """(h, noise): mean clock state over the donor's organs that are not `tissue`'s (weights: how well each clock is read), and the covariance
        of its error from random halves of the organs."""
        T = [t for t in self.x if G.organ(t) != G.organ(tissue) and self.rel[t] > .1]
        V = pd.concat([self.x[t].rename(t) for t in T], axis=1)
        w = np.array([self.rel[t] for t in T])
        have = V.notna().to_numpy()
        v = V.fillna(0).to_numpy()
        mean = lambda k: (v * w * k).sum(1) / np.maximum((w * k).sum(1), 1e-9)          # noqa: E731
        organs = np.array([G.organ(t) for t in T])
        n_org = np.array([len(set(organs[k])) for k in have])
        ok = n_org >= MIN_ORGANS
        rng, N, names = np.random.default_rng([612, seed]), [], np.unique(organs)
        for _ in range(20):
            half = np.isin(organs, rng.permutation(names)[: len(names) // 2])
            a, b = have & half, have & ~half
            k = ok & (a.sum(1) >= 2) & (b.sum(1) >= 2)
            d = L.two(mean(a) - mean(b))[k]
            wa, wb = ((w * q[k]).sum(1) for q in (a, b))
            f = wa * wb / (wa + wb) ** 2                                               # error of the full mean from the difference of its halves
            N.append((d * f[:, None]).T @ d / len(d))
        return pd.Series(mean(have), index=V.index)[ok], np.mean(N, 0)


def organ_context(body: Body, tissue, axes=AXES, hours=False):
    """The organ's genes against the body's clock state outside it; `own`: the organ's own clock state; `hour`: state of the recorded hour (memory only)."""
    r = body.m[body.m.tissue == tissue].set_index("donor")
    h, noise = body.outside(tissue)
    r = r.loc[[d for d in r.index if d in h.index]]
    if len(r) < MIN_N:
        return None
    y, _ = expression(tissue)
    y = y.loc[r.index]
    c = L.Context(f"{tissue}|{body.group}", r.index, y, h.loc[r.index].to_numpy(), noise=noise, design=design(r), axes=axes, axes_from=~y.columns.isin(list(C.EXCLUDED)),
                  info=dict(tissue=tissue, group=body.group, organ=G.organ(tissue)))
    if tissue in body.x:
        c.own = c.project(body.x[tissue].loc[r.index].to_numpy())
    if hours:
        ok = np.isfinite(r.hour.to_numpy())
        c.hour = c.project(np.where(ok, np.exp(1j * np.nan_to_num(r.hour.to_numpy()) * C.W24), 0))
    return c


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(4)
    m = meta()
    for t in sorted(m.tissue.unique()):
        y, _ = expression(t, m)
        print(t, y.shape, flush=True)
