"""A429 step 2a: random genome-wide subsample (>= 20,000 cells per organ) for the expression-matching variable.

Run in `census_env`. Per organ (seed [429, organ index]): random windows of 20,000 consecutive soma_joinids starting at a random requested
cell (so windows fall in datasets in proportion to their requested cells), each read over all genes (raw counts); the
requested cells in the window are kept until 20,000 cells (lung: 20 blocks of 1,000 consecutive requested cells, the
first version of this script, kept since it ran cleanly; the later windows are bounded because a block spanning a wide
soma_joinid range exhausted memory). One Census read costs about 60 s whatever its size, hence few large blocks. Cells are summed
into rows donor x dataset x fine type; saved as sparse row sums (rows x genes), row metadata, depth (all-gene sum) and
the gene table. No clock statistic is computed.

    python a429_subsample.py [organ ...]   (default: all; one process per organ, at most 4 at once)
Output `$SCCC_DATA/cells/a429_celltype_map/`: subsample_<organ>.npz, subsample_<organ>_rows.csv, genes_census.csv.
"""
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

import a429_common as C

N_CELLS, WINDOW = 20_000, 20_000
MAX_PER_WINDOW = {"heart": 4_000}  # heart: the first run took 20,000 cells from 2 windows (2 datasets, 4 donors); capped for more spread


def main(organs):
    import cellxgene_census as cc
    import tiledbsoma as soma
    t0 = time.time()
    req = C.request()
    ctx = soma.SOMATileDBContext(tiledb_config={"soma.init_buffer_bytes": str(256 * 2**20),
                                                "sm.compute_concurrency_level": "4", "sm.io_concurrency_level": "8"})
    census = cc.open_soma(census_version=C.VERSION, context=ctx)
    try:
        exp = census["census_data"]["homo_sapiens"]
        f = C.DEST / "genes_census.csv"
        if f.exists():
            var = pd.read_csv(f)
        else:
            var = C.var_table(exp)
            var.to_csv(f, index=False)
        X = exp.ms["RNA"].X["raw"]
        nvar = int(var.soma_joinid.max()) + 1
        for oi, o in enumerate(C.ORGANS):
            if o not in organs:
                continue
            r = req[req.organ == o].reset_index(drop=True)
            rng = np.random.default_rng([429, oi])
            sj_o = r.soma_joinid.to_numpy()
            rows, got, k = [], 0, 0
            while got < N_CELLS:
                # window of WINDOW consecutive soma_joinids starting at a random requested cell (bounded read)
                s0 = int(sj_o[rng.integers(len(sj_o))])
                i0, i1 = np.searchsorted(sj_o, s0), np.searchsorted(sj_o, s0 + WINDOW)
                b = r.iloc[i0:min(i1, i0 + N_CELLS - got, i0 + MAX_PER_WINDOW.get(o, N_CELLS))]
                sj = b.soma_joinid.to_numpy()
                lo, hi = int(sj.min()), int(sj.max())
                rr, cc_, vv = [], [], []
                for t in X.read((slice(lo, hi), slice(None))).tables():  # streamed: memory stays small
                    d0 = t["soma_dim_0"].to_numpy()
                    pos = np.searchsorted(sj, d0)
                    ok = (pos < len(sj)) & (sj[np.minimum(pos, len(sj) - 1)] == d0)
                    rr.append(pos[ok]), cc_.append(t["soma_dim_1"].to_numpy()[ok]), vv.append(t["soma_data"].to_numpy()[ok])
                A = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc_))), shape=(len(sj), nvar))
                rows.append((b, A))
                got += len(sj)
                k += 1
                print(o, k, got, f"{time.time() - t0:.0f}s", flush=True)
            meta = pd.concat([b for b, _ in rows], ignore_index=True)
            A = sp.vstack([a for _, a in rows]).tocsr()
            key = meta.organ + "|" + meta.dataset_id + "|" + meta.donor_id + "|" + meta.fine_type
            code, uniq = pd.factorize(key)
            G = sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(len(uniq), len(code)))
            S = (G @ A).tocsr()
            gm = pd.DataFrame({"key": uniq, "n_cells": np.asarray(G.sum(1)).ravel(), "depth": np.asarray(S.sum(1)).ravel()})
            sp.save_npz(C.DEST / f"subsample_{o}.npz", S)
            gm.to_csv(C.DEST / f"subsample_{o}_rows.csv", index=False)
            print(o, "cells", len(meta), "rows", len(uniq), f"{time.time() - t0:.0f}s", flush=True)
    finally:
        census.close()


if __name__ == "__main__":
    import sys
    main(sys.argv[1:] or C.ORGANS)
