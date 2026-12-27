"""A626, post hoc control (after the registered scoring; outputs play no part): is the state that the cell types of an atlas share a clock's?

    python gate.py [--perm 2000]           # ../output/gate.csv: atlas x setting

The rule of the method: a clock state is read only where the covariance of the clock genes between a donor's cell types is clock-shaped (`Dataset.gate`: in the clock plane, more
than with donors exchanged and than with random acrophases). `in_plane / off_plane`: shared variance per axis inside the plane of the clock against the other axes of the
14 genes; what disturbs all genes alike has the ratio 1.
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import cells as S  # noqa: E402
import settings as W  # noqa: E402
from clocksync import Dataset  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT = HERE.parents[1] / "output"


def table(atlas, donors, min_stratum=3):
    t = S.table(atlas)
    t = t[(t.n_cells >= S.MIN_CELLS) & (t.depth >= S.MIN_DEPTH) & (t.cell != "erythroid cell") & t.donor.isin(donors)]
    t = t[t.groupby(["cell", "stratum"]).donor.transform("size") >= min_stratum].drop_duplicates(["donor", "cell"])
    t = t[t.groupby("cell").donor.transform("size") >= S.MIN_DONORS]
    return t[t.groupby("donor").cell.transform("size") >= 2]


def shared(t):
    """Covariance of the clock genes between the cell types of a donor (design of the units taken out): variance per axis in the plane of the clock and outside it."""
    genes, Z = list(C.CLOCK.genes), {}
    for k, q in t.groupby("cell"):
        q = q.reset_index(drop=True)
        E = C.Expression.from_counts(q[[c for c in q.columns if c not in S.META]], q.depth.to_numpy(float), min_cpm=0)
        B = L.basis(np.c_[np.ones(len(q)), S.design(q)])
        y = E.y.reindex(columns=genes).to_numpy(float)
        y = y - B @ (B.T @ y)
        ok = (E.counts.reindex(genes) >= 3).to_numpy()
        Z[k] = pd.DataFrame(np.where(ok, y, np.nan), index=q.donor, columns=genes)
    M, n = np.zeros((14, 14)), np.zeros((14, 14))
    names = list(Z)
    for a in range(len(names)):
        for b in range(a):
            x, y = Z[names[a]].align(Z[names[b]], join="inner", axis=0)
            use = np.outer(x.notna().any().to_numpy(), y.notna().any().to_numpy())
            c = x.fillna(0).to_numpy().T @ y.fillna(0).to_numpy()
            for m, u in ((c, use), (c.T, use.T)):
                M, n = M + m, n + u * len(x)
    M = np.divide(M, n, out=np.zeros_like(M), where=n > 0)
    w = C.CLOCK.amp * np.exp(1j * C.CLOCK.psi)                                         # amplitude and hour of every clock gene
    P = L.basis(np.c_[w.real, w.imag])
    inside = np.trace(P.T @ M @ P) / 2
    return inside, (np.trace(M) - 2 * inside) / 12


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--perm", type=int, default=2000)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(6)
    rows = []
    for atlas in S.ATLASES:
        for s, d in W.split(atlas).items():
            if len(d) < S.MIN_DONORS:
                continue
            t = table(atlas, d)
            if t.cell.nunique() < 2:
                continue
            inside, off = shared(t)
            p = t.rename(columns={"cell": "compartment"})
            q = Dataset(p[["donor", "compartment", "n_cells", "depth", *[g for g in p.columns if g in set(C.CLOCK.genes)]]], anchors=None, strata=t.drop_duplicates("donor").set_index("donor").stratum, mixed_strata=False).gate(n_perm=a.perm)
            rows.append(dict(atlas=atlas, setting=s, donors=t.donor.nunique(), cell_types=t.cell.nunique(), clock_cov=q.clock_cov, clock_share=q.clock_share, share_null=q.share_null_mean, p_pairing=q.p_pairing, p_acrophase=q.p_acrophase, passes=bool(q.passes),
                             in_plane=inside, off_plane=off, ratio=inside / off))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "gate.csv", index=False)
    print(pd.DataFrame(rows).round(3).to_string())
