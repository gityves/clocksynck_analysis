"""A563: donor pseudobulks (all genes) of the T cells of the Reed breast atlas (parses downloaded data: `python -I`).

Author labels `level2`: CD4_T = CD4_Th, CD4_naive; CD8_T = CD8_Tc1, CD8_Tem, CD8_Trm; T = both.

    python -I build_a563.py H5AD OUT.parquet
"""
import sys

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

CLASS = {"CD4_Th": "CD4_T", "CD4_naive": "CD4_T", "CD8_Tc1": "CD8_T", "CD8_Tem": "CD8_T", "CD8_Trm": "CD8_T"}
CHUNK = 50_000


def text(x):
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in x], dtype=object)


def labels(h, c):
    g = h["obs"][c]
    return text(g["categories"][()])[g["codes"][()]]


def main(path, out):
    with h5py.File(path, "r") as h:
        kind, donor = pd.Series(labels(h, "level2")).map(CLASS), labels(h, "donor_id")
        cells = np.flatnonzero(kind.notna())
        rows = pd.concat([pd.DataFrame(dict(cell=cells, donor=donor[cells], compartment=kind[cells].to_numpy())),
                          pd.DataFrame(dict(cell=cells, donor=donor[cells], compartment="T"))])
        group = rows.groupby(["donor", "compartment"]).ngroup().to_numpy()
        S = sp.csr_matrix((np.ones(len(rows)), (group, rows.cell)), shape=(group.max() + 1, len(kind))).tocsc()
        names = h["raw/var/feature_name"]
        names = text(names[()]) if isinstance(names, h5py.Dataset) else text(names["categories"][()])[names["codes"][()]]
        X, total = h["raw/X"], sp.csr_matrix((S.shape[0], len(names)))
        indptr = X["indptr"][()]
        for a in range(0, len(kind), CHUNK):
            b = min(a + CHUNK, len(kind))
            if S[:, a:b].nnz:
                lo, hi = indptr[a], indptr[b]
                total = total + S[:, a:b] @ sp.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[a:b + 1] - lo), shape=(b - a, len(names)))
    keys = rows.groupby(["donor", "compartment"]).size().rename("n_cells").reset_index()
    table = pd.DataFrame(total.toarray().astype(np.float32), columns=names)
    table = table.loc[:, ~table.columns.duplicated()]
    keys["depth"] = np.asarray(total.sum(1)).ravel()
    pd.concat([keys, table], axis=1).to_parquet(out)
    print(keys.groupby("compartment").n_cells.describe().round(0))


if __name__ == "__main__":
    main(*sys.argv[1:3])
