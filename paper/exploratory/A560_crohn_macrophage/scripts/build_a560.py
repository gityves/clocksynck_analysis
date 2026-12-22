"""A560: ileal macrophage pseudobulks of IBDverse with the mix of subtypes held constant (all genes; parses downloaded data: `python -I`).

Per donor and condition, from the author labels: `resident` = CD163hi and CD163lo macrophages drawn 1:2 (the healthy ratio), as many cells as
the donor allows, at least 21; `mixed0`-`mixed4` = the same number of cells drawn at random from all its myeloid cells (natural mix).

    python -I build_a560.py H5AD OUT_DIR
Output: OUT_DIR/pseudobulk.h5ad (format of atlas_wg/ibdverse), donors.csv, PROVENANCE.md.
"""
import datetime
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

HIGH, LOW, DRAWS, CHUNK = "Macrophage CD163hi", "Macrophage CD163lo", 5, 50_000


def text(x):
    return np.array([v.decode() if isinstance(v, bytes) else v for v in x], dtype=object)


def labels(h, column):
    g = h["obs"][column]
    codes = g["codes"][()]
    return np.where(codes < 0, "NA", text(g["categories"][()])[np.clip(codes, 0, None)]).astype(str)


def main(path, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(560)
    with h5py.File(path, "r") as h:
        o = pd.DataFrame({c: labels(h, c) for c in ("donor_id", "tissue", "disease", "author_inflammation_status", "author_cell_type",
                                                    "author_cell_type_category")})
        o["condition"] = np.where(o.disease == "normal", "healthy",
                                  np.where(o.author_inflammation_status == "inflamed", "crohn_inflamed", "crohn_uninflamed"))
        myeloid = o[(o.tissue == "ileum") & (o.author_cell_type_category == "Myeloid")]
        groups, cells = [], []
        for (donor, condition), x in myeloid.groupby(["donor_id", "condition"]):
            high, low = (x.index[x.author_cell_type == t].to_numpy() for t in (HIGH, LOW))
            k = min(len(high), len(low) // 2)
            if k < 7:
                continue
            picks = {"resident": np.concatenate([rng.choice(high, k, False), rng.choice(low, 2 * k, False)])}
            picks |= {f"mixed{i}": rng.choice(x.index.to_numpy(), 3 * k, False) for i in range(DRAWS)}
            for name, chosen in picks.items():
                cells.append(np.column_stack([np.full(3 * k, len(groups)), chosen]))
                groups.append((donor, condition, name, 3 * k))
        member = np.concatenate(cells)
        S = sp.csr_matrix((np.ones(len(member)), (member[:, 0], member[:, 1])), shape=(len(groups), len(o))).tocsc()
        names = h["raw/var/feature_name"]
        names = text(names[()]) if isinstance(names, h5py.Dataset) else text(names["categories"][()])[names["codes"][()]]
        X, total = h["raw/X"], sp.csr_matrix((len(groups), len(names)))
        indptr = X["indptr"][()]
        for a in range(0, len(o), CHUNK):
            b = min(a + CHUNK, len(o))
            if S[:, a:b].nnz:
                lo, hi = indptr[a], indptr[b]
                total = total + S[:, a:b] @ sp.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[a:b + 1] - lo),
                                                          shape=(b - a, len(names)))
            print(b, len(o), flush=True)
    g = pd.DataFrame(groups, columns=["donor_id", "condition", "cell_type", "n_cells"])
    obs = pd.DataFrame(dict(donor_id=g.donor_id, tissue="ileum|" + g.condition, tissue_general="ileum", cell_type=g.cell_type,
                            assay="10x 3' v3", n_cells=g.n_cells, depth=np.asarray(total.sum(1)).ravel()))
    ad.AnnData(X=total.astype(np.float32), obs=obs, var=pd.DataFrame(dict(feature_name=names.astype(str)),
                                                                   index=np.arange(len(names)).astype(str))).write_h5ad(out / "pseudobulk.h5ad")
    d = g.groupby("donor_id").condition.agg(lambda s: "normal" if set(s) == {"healthy"} else "Crohn disease").rename("disease")
    d.reset_index().to_csv(out / "donors.csv", index=False)
    (out / "PROVENANCE.md").write_text(f"# IBDverse ileal macrophages, fixed mix (A560)\n- Built {datetime.date.today()} by "
                                       f"`paper/exploratory/A560_crohn_macrophage/scripts/build_a560.py` from {path} (raw/X), seed 560.\n")
    print(g[g.cell_type == "resident"].groupby("condition").n_cells.describe().round(1).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:3])
