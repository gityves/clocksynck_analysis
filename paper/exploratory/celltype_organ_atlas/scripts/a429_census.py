"""A429 step 3: Census query (gene-limited counts of the requested cells) and donor x dataset x fine-type pseudobulks.

Run in `census_env` (launcher `run_census_env.sh`, through `paper/common/run.sh`, detached).
Stages
  query   4 worker processes read contiguous soma_joinid chunks (all genes, `X["raw"]`, then keep the requested cells and
          the 14 clock genes + the genes of the 100 companion sets per organ); per-chunk files in `chunks/` (resumable);
          the parent merges them into counts.npz (cells x genes, int32), cells.csv, depth (all-gene count sum per cell),
          genes.csv and PROVENANCE.md. (Reading all genes is faster than a var-filtered query: 62 s vs 97 s per 10,000 cells.)
  pb      pseudobulks per organ: rows donor|dataset x fine type with >= 50 cells; stratum = dataset|assay; columns donor,
          compartment, stratum, depth, n_cells, 14 clock genes and companion genes (`pseudobulk_<organ>.parquet`).
Cells: `a429_common.request` (adult normal primary, mapped types, majority assay, groups >= 50 cells).

    paper/common/run.sh .../run_census_env.sh a429_census.py --stage query
"""
import argparse
import hashlib
import subprocess
import sys
import time
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import a429_common as C

CHUNK, GAP, WORKERS = 50_000, 10_000, 4
CHUNKS = C.DEST / "chunks"
CLOCK = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "RORA", "TEF", "CIART"]


def gene_list() -> list[str]:
    s = pd.read_csv(C.OUT / "a429_sets.csv")
    g = list(CLOCK)
    seen = set(g)
    for x in s.genes:
        for y in x.split(";"):
            if y not in seen:
                seen.add(y), g.append(y)
    return g


def chunks(req: pd.DataFrame):
    """Contiguous soma_joinid ranges (lo, hi) covering the requested cells; gaps > GAP start a new interval, long ones split."""
    s = req.soma_joinid.to_numpy()
    br = np.flatnonzero(np.diff(s) > GAP)
    lo, hi = np.r_[s[0], s[br + 1]], np.r_[s[br], s[-1]]
    out = []
    for a, b in zip(lo, hi):
        out += [(int(x), int(min(x + CHUNK - 1, b))) for x in range(int(a), int(b) + 1, CHUNK)]
    # drop chunks with no requested cell
    return [(a, b) for a, b in out if ((s >= a) & (s <= b)).any()]


def worker(k: int):
    import cellxgene_census as cc
    import tiledbsoma as soma
    t0 = time.time()
    req = C.request()
    genes = gene_list()
    ctx = soma.SOMATileDBContext(tiledb_config={"soma.init_buffer_bytes": str(256 * 2**20),
                                                "sm.compute_concurrency_level": "4", "sm.io_concurrency_level": "8"})
    census = cc.open_soma(census_version=C.VERSION, context=ctx)
    exp = census["census_data"]["homo_sapiens"]
    var = pd.read_csv(C.DEST / "genes_census.csv").drop_duplicates("sym")
    col = {s: i for i, s in enumerate(genes)}
    var = var[var.sym.isin(col)]
    vlut = np.full(int(pd.read_csv(C.DEST / "genes_census.csv").soma_joinid.max()) + 1, -1, dtype=np.int64)
    vlut[var.soma_joinid.to_numpy()] = [col[s] for s in var.sym]
    X = exp.ms["RNA"].X["raw"]
    sj_all = req.soma_joinid.to_numpy()
    todo = chunks(req)
    for ci, (a, b) in enumerate(todo):
        if ci % WORKERS != k:
            continue
        f = CHUNKS / f"chunk_{ci:05d}.npz"
        if f.exists():
            continue
        i0, i1 = np.searchsorted(sj_all, a), np.searchsorted(sj_all, b, side="right")
        sj = sj_all[i0:i1]
        rr, cc_, vv = [], [], []
        depth = np.zeros(i1 - i0)
        for t in X.read((slice(a, b), slice(None))).tables():
            d0 = t["soma_dim_0"].to_numpy()
            pos = np.searchsorted(sj, d0)
            ok = (pos < len(sj)) & (sj[np.minimum(pos, len(sj) - 1)] == d0)
            dat = t["soma_data"].to_numpy()
            depth += np.bincount(pos[ok], weights=dat[ok], minlength=len(sj))
            c = vlut[t["soma_dim_1"].to_numpy()]
            ok &= c >= 0
            rr.append(pos[ok]), cc_.append(c[ok]), vv.append(np.rint(dat[ok]).astype(np.int32))
        M = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc_))), shape=(len(sj), len(genes)),
                          dtype=np.int32)
        sp.save_npz(f, M)
        np.save(CHUNKS / f"depth_{ci:05d}.npy", depth)
        np.save(CHUNKS / f"start_{ci:05d}.npy", np.array([i0, i1]))
        print(f"worker {k} chunk {ci}/{len(todo)} cells {len(sj)} nnz {M.nnz} {time.time() - t0:.0f}s", flush=True)
    census.close()


def query():
    t0 = time.time()
    C.DEST.mkdir(parents=True, exist_ok=True)
    CHUNKS.mkdir(exist_ok=True)
    req = C.request()
    todo = chunks(req)
    print(f"cells {len(req)}, chunks {len(todo)}, genes {len(gene_list())}", flush=True)
    procs = [subprocess.Popen([sys.executable, "-u", __file__, "--stage", "worker", "--k", str(k)]) for k in range(WORKERS)]
    codes = [p.wait() for p in procs]
    if any(codes):
        raise SystemExit(f"workers failed: {codes}")
    genes = gene_list()
    mats, depth, i0s = [], np.zeros(len(req)), []
    for ci in range(len(todo)):
        i0, i1 = np.load(CHUNKS / f"start_{ci:05d}.npy")
        mats.append((i0, sp.load_npz(CHUNKS / f"chunk_{ci:05d}.npz")))
        depth[i0:i1] = np.load(CHUNKS / f"depth_{ci:05d}.npy")
    X = sp.csr_matrix((len(req), len(genes)), dtype=np.int32)
    X = sp.vstack([m for _, m in sorted(mats, key=lambda x: x[0])]).tocsr()
    assert X.shape[0] == len(req), (X.shape, len(req))
    sp.save_npz(C.DEST / "counts.npz", X)
    req.assign(depth=depth).to_parquet(C.DEST / "cells.parquet")
    pd.Series(genes).to_csv(C.DEST / "genes.csv", index=False, header=False)
    sha = hashlib.sha256((C.DEST / "counts.npz").read_bytes()).hexdigest()
    import cellxgene_census as cc
    size = (C.DEST / "counts.npz").stat().st_size
    (C.DEST / "PROVENANCE.md").write_text(
        f"# A429 per-cell counts (cell-type clock map per organ)\n- CELLxGENE Census {C.VERSION} (homo_sapiens, X \"raw\"), "
        f"downloaded {date.today()} via cellxgene_census {cc.__version__}.\n- Query: obs filter tissue_general in {C.ORGANS}, "
        f"is_primary_data, disease == 'normal', adult donors (step 0 rule), Census cell_type in the A429 label table "
        f"(`paper/exploratory/celltype_organ_atlas/output/a429_labels.csv`, enters), donor's majority assay per organ x dataset, "
        f"groups donor x dataset x fine type with >= 50 cells: {len(req)} cells (`cells.parquet`, with all-gene count sum `depth`). "
        f"Reads: contiguous soma_joinid chunks of {CHUNK}, all genes, keeping {len(genes)} genes (14 clock genes + the union of "
        f"the 100 companion sets per organ, `a429_sets.csv`; Census feature_name, BMAL1 -> ARNTL; first occurrence of a symbol).\n"
        f"- Script `paper/exploratory/celltype_organ_atlas/scripts/a429_census.py`; {time.time() - t0:.0f} s; counts.npz "
        f"{size / 1e6:.1f} MB, {X.nnz} non-zeros.\n- sha256 of counts.npz: {sha}\n- Untrusted data: parse only.\n")
    print(f"saved {size / 1e6:.1f} MB nnz {X.nnz} sha {sha} {time.time() - t0:.0f}s", flush=True)


def pseudobulk():
    genes = pd.read_csv(C.DEST / "genes.csv", header=None)[0].tolist()
    X = sp.load_npz(C.DEST / "counts.npz").tocsr()
    cells = pd.read_parquet(C.DEST / "cells.parquet")
    cells["donor"] = cells.dataset_id.str[:8] + "|" + cells.donor_id
    cells["stratum"] = cells.dataset_id.str[:8] + "|" + cells.assay
    rows = []
    for o in C.ORGANS:
        m = np.flatnonzero((cells.organ == o).to_numpy())
        c = cells.iloc[m]
        key = c.donor + "~" + c.fine_type
        code, uniq = pd.factorize(key)
        G = sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(len(uniq), len(code)))
        S = (G @ X[m]).toarray().astype(np.int64)
        first = c.groupby(code).first()
        t = pd.DataFrame({"donor": first.donor.to_numpy(), "compartment": first.fine_type.to_numpy(),
                          "stratum": first.stratum.to_numpy(), "role": first.role.to_numpy(),
                          "depth": np.bincount(code, weights=c.depth.to_numpy()),
                          "n_cells": np.bincount(code)})
        t = pd.concat([t, pd.DataFrame(S, columns=genes)], axis=1)
        t = t[t.n_cells >= C.MIN_CELLS].reset_index(drop=True)
        t.to_parquet(C.DEST / f"pseudobulk_{o}.parquet")
        rows.append(t.groupby("compartment").agg(donors=("donor", "nunique"), datasets=("stratum", lambda s: s.str[:8].nunique()),
                                                 cells=("n_cells", "sum")).assign(organ=o).reset_index())
    pd.concat(rows).to_csv(C.OUT / "a429_pseudobulk_counts.csv", index=False)
    print(pd.concat(rows).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["query", "worker", "pb"], default="query")
    ap.add_argument("--k", type=int, default=0)
    a = ap.parse_args()
    {"query": query, "worker": lambda: worker(a.k), "pb": pseudobulk}[a.stage]()
