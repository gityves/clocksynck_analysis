"""A429 step 3: Census query (gene-limited counts of the requested cells) and donor x dataset x fine-type pseudobulks.

Run in `census_env` (launcher `run_census_env.sh`, through `paper/common/run.sh`, detached).
Stages
  query   4 worker processes read contiguous soma_joinid chunks (all genes, `X["raw"]`, then keep the requested cells and
          the 14 clock genes + the genes of the 100 companion sets per organ); per-chunk files in `chunks/` (resumable);
          the parent merges them into counts.npz (cells x genes, int32), cells.csv, depth (all-gene count sum per cell),
          genes.csv and PROVENANCE.md. (Reading all genes is faster than a var-filtered query: 62 s vs 97 s per 10,000 cells.)
  chunkpb pseudobulks straight from the chunk files (used for A429; `pb` needs the > 30 GB merge).
  --panel a437   the same cells and chunks, keeping the A437 glucocorticoid panel (`a437_panel.csv`) instead; files go to
          `chunks_a437/`, `pseudobulk_<organ>_a437.parquet`, `genes_a437.csv`, `PROVENANCE_a437.md` (A429 files untouched).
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
PANEL = ""  # "" (A429 genes) or "a437" (set by --panel)
CLOCK = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "RORA", "TEF", "CIART"]


def gene_list() -> list[str]:
    if PANEL == "a437":
        return pd.read_csv(C.OUT / "a437_panel.csv").gene.tolist()
    s = pd.read_csv(C.SETS)
    g = list(CLOCK) + (["NR3C1"] if C.BATCH != "a429" else [])
    seen = set(g)
    for x in s.genes:
        for y in x.split(";"):
            if y not in seen:
                seen.add(y), g.append(y)
    nr = C.OUT / f"{C.BATCH}_nr3c1_sets.csv"
    if nr.exists():
        g += [y for y in dict.fromkeys(pd.read_csv(nr).gene) if y not in seen and y != "NR3C1"]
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
    procs = [subprocess.Popen([sys.executable, "-u", __file__, "--stage", "worker", "--k", str(k), "--panel", PANEL])
             for k in range(WORKERS)]
    codes = [p.wait() for p in procs]
    if any(codes):
        raise SystemExit(f"workers failed: {codes}")
    if PANEL or C.BATCH != "a429":  # chunk-wise pseudobulks (the single merge needs > 30 GB)
        return chunk_pseudobulk()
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
        f"(`{C.LABELS.relative_to(C.HERE.parents[0])}`, enters), donor's majority assay per organ x dataset, "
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
    pd.concat(rows).to_csv(C.OUT / f"{C.BATCH}_pseudobulk_counts.csv", index=False)
    print(pd.concat(rows).to_string())


def chunk_pseudobulk():
    """Pseudobulks straight from the chunk files (the single counts.npz merge of `query` needs > 30 GB): per chunk, sums
    by donor|dataset x fine type; then the `pb` outputs. PROVENANCE.md lists the sha256 of every chunk file."""
    t0 = time.time()
    req = C.request()
    genes = gene_list()
    todo = chunks(req)
    req["donor"] = req.dataset_id.str[:8] + "|" + req.donor_id
    req["stratum"] = req.dataset_id.str[:8] + "|" + req.assay
    code, uniq = pd.factorize(req.organ + "~" + req.donor + "~" + req.fine_type)
    S = np.zeros((len(uniq), len(genes)), dtype=np.int64)
    depth = np.zeros(len(req))
    sha = []
    for ci in range(len(todo)):
        f = CHUNKS / f"chunk_{ci:05d}.npz"
        i0, i1 = np.load(CHUNKS / f"start_{ci:05d}.npy")
        M = sp.load_npz(f).tocsr()
        assert M.shape == (i1 - i0, len(genes)), (ci, M.shape)
        c = code[i0:i1]
        G = sp.csr_matrix((np.ones(len(c)), (c, np.arange(len(c)))), shape=(len(uniq), len(c)))
        S += (G @ M).toarray().astype(np.int64)
        depth[i0:i1] = np.load(CHUNKS / f"depth_{ci:05d}.npy")
        sha.append(dict(chunk=f.name, rows=int(i1 - i0), nnz=int(M.nnz), sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        if ci % 50 == 0:
            print(f"chunk {ci}/{len(todo)} {time.time() - t0:.0f}s", flush=True)
    sfx = f"_{PANEL}" if PANEL else ""
    if not PANEL:
        req.assign(depth=depth).drop(columns=["donor", "stratum"]).to_parquet(C.DEST / "cells.parquet")
    pd.Series(genes).to_csv(C.DEST / f"genes{sfx}.csv", index=False, header=False)
    man = pd.DataFrame(sha)
    man.to_csv(C.DEST / f"chunks_manifest{sfx}.csv", index=False)
    first = req.groupby(code).first()
    full = pd.DataFrame({"organ": first.organ.to_numpy(), "donor": first.donor.to_numpy(),
                         "compartment": first.fine_type.to_numpy(), "stratum": first.stratum.to_numpy(),
                         "role": first.role.to_numpy(), "depth": np.bincount(code, weights=depth),
                         "n_cells": np.bincount(code)})
    full = pd.concat([full, pd.DataFrame(S, columns=genes)], axis=1)
    full = full[full.n_cells >= C.MIN_CELLS]
    rows = []
    for o in C.ORGANS:
        t = full[full.organ == o].drop(columns="organ").reset_index(drop=True)
        t.to_parquet(C.DEST / f"pseudobulk_{o}{sfx}.parquet")
        rows.append(t.groupby("compartment").agg(donors=("donor", "nunique"), datasets=("stratum", lambda s: s.str[:8].nunique()),
                                                 cells=("n_cells", "sum")).assign(organ=o).reset_index())
    import cellxgene_census as cc
    what = (f"the A437 glucocorticoid panel (`a437_panel.csv`: FKBP5, TSC22D3, ZBTB16, KLF9, NR3C1 + 100 companion sets "
            f"per organ, `a437_sets.csv`)" if PANEL else
            "14 clock genes + the union of the 100 companion sets per organ, `a429_sets.csv`")
    (C.DEST / f"PROVENANCE{sfx}.md").write_text(
        f"# A429{sfx} per-cell counts (cell-type clock map per organ)\n- CELLxGENE Census {C.VERSION} (homo_sapiens, X \"raw\"), "
        f"downloaded {'2026-11-28/29' if C.BATCH == 'a429' and not PANEL else date.today()} via cellxgene_census {cc.__version__}.\n- Query: obs filter tissue_general in {C.ORGANS}, "
        f"is_primary_data, disease == 'normal', adult donors (step 0 rule), Census cell_type in the A429 label table "
        f"(`{C.LABELS.relative_to(C.HERE.parents[0])}`, enters), donor's majority assay per organ x dataset, "
        f"groups donor x dataset x fine type with >= 50 cells: {len(req)} cells (`cells.parquet`, with all-gene count sum `depth`). "
        f"Reads: contiguous soma_joinid chunks of {CHUNK}, all genes, keeping {len(genes)} genes ({what}; Census "
        f"feature_name, BMAL1 -> ARNTL; first occurrence of a symbol).\n"
        f"- Per-cell counts stay in `{CHUNKS.name}/` ({len(man)} chunk files, {man.nnz.sum()} non-zeros; sha256 per file in "
        f"`chunks_manifest{sfx}.csv`); pseudobulks `pseudobulk_<organ>{sfx}.parquet` built from them chunk by chunk.\n"
        f"- Script `paper/exploratory/celltype_organ_atlas/scripts/a429_census.py` (`--stage chunkpb{' --panel ' + PANEL if PANEL else ''}`).\n"
        f"- sha256 of chunks_manifest{sfx}.csv: {hashlib.sha256((C.DEST / f'chunks_manifest{sfx}.csv').read_bytes()).hexdigest()}\n"
        f"- Untrusted data: parse only.\n")
    out = pd.concat(rows)
    if not PANEL:
        out.to_csv(C.OUT / f"{C.BATCH}_pseudobulk_counts.csv", index=False)
    print(out.to_string(), f"\n{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["query", "worker", "pb", "chunkpb"], default="query")
    ap.add_argument("--k", type=int, default=0)
    ap.add_argument("--panel", choices=["", "a437"], default="")
    a = ap.parse_args()
    if a.panel:
        PANEL, CHUNKS = a.panel, C.DEST / f"chunks_{a.panel}"
    {"query": query, "worker": lambda: worker(a.k), "pb": pseudobulk, "chunkpb": chunk_pseudobulk}[a.stage]()
