"""A429 step 2a: random genome-wide subsample (>= 20,000 cells per organ) for the expression-matching variable.

Run in `census_env`. Per organ (seed [429, organ index]): 20 blocks of 1000 consecutive cells of the organ's request
(`a429_common.request`, soma_joinid order, so blocks are random draws proportional to dataset size), each read over all
genes (raw counts) from its soma_joinid range; only the requested cells are kept (20,000 per organ). One Census read costs about 60 s whatever its size, hence few large blocks. Cells are summed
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

N_BLOCKS, BLOCK = 20, 1000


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
            starts = np.sort(rng.choice(len(r) - BLOCK, N_BLOCKS, replace=False))
            rows = []
            for k, s0 in enumerate(starts):
                b = r.iloc[s0:s0 + BLOCK]
                lo, hi = int(b.soma_joinid.min()), int(b.soma_joinid.max())
                sj = b.soma_joinid.to_numpy()
                tabs = [t for t in X.read((slice(lo, hi), slice(None))).tables()]
                rr, cc_, vv = [], [], []
                for t in tabs:
                    d0 = t["soma_dim_0"].to_numpy()
                    ok = np.isin(d0, sj)
                    rr.append(np.searchsorted(sj, d0[ok])), cc_.append(t["soma_dim_1"].to_numpy()[ok])
                    vv.append(t["soma_data"].to_numpy()[ok])
                A = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc_))), shape=(BLOCK, nvar))
                rows.append((b, A))
                if True:
                    print(o, k, f"{time.time() - t0:.0f}s", flush=True)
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
