"""A479: all-gene group pseudobulks of the four pooled MASLD liver studies (twin of `$SCCC_DATA/masld/<GSE>/pseudobulk`).

The legacy builders (scCircadianCancer/legacy/desync/validation/masld/scripts/build_{masld,gse289173,gse244832,gse256398}.py)
summed only the 68 panel genes per (sample, class). This script repeats their grouping without the panel: the same QC,
the same cell labels (read from the stored annotation, never recomputed: `work/cells_obs.csv.gz` for GSE289173 and
GSE256398; author `cell.annotation` through the legacy `CLASS` map for GSE202379; cluster labels of
`pseudobulk/clusters.csv` for GSE244832), the same (sample, class) keys. Output `$SCCC_DATA/masld/<GSE>/pseudobulk_genome/
pseudobulk.h5ad` (X sparse float32 counts, var feature_name = symbol) with the obs of the panel pseudobulk, a check against
it (groups, n_cells, depth, every panel gene) and a PROVENANCE.md.

    python -I build_masld_genome.py <GSE202379|GSE289173|GSE244832|GSE256398>   (run through paper/common/run.sh)

The inputs are downloaded data and are only parsed (h5py / pandas / numpy), nothing is executed.
"""

import datetime
import hashlib
import os
import sys
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "4"

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "masld"
ALIAS = {"BMAL1": ("ARNTL",), "BMAL2": ("ARNTL2",), "CIART": ("C1orf51", "CHRONO")}
CHUNK = 20_000
CLASS_202379 = {"Hepatocytes": "hepatocyte", "Cholangiocytes": "cholangiocyte", "Endothelial": "endothelial",
                "Stellate": "stellate", "Macrophages": "macrophage", "Lymphocytes": "lymphocyte", "B-cell 1": "B",
                "B-cell 2": "B", "Neutrophils": "neutrophil"}
SUBSET_256398 = ["S12", "S13", "S14", "S15", "S16", "S17", "S18", "S19", "S20", "S21", "S23", "S27", "S28", "S33", "S35",
                 "S36", "S38"]
SCRIPTS = "desync/validation/masld/scripts/build_{masld,gse289173,gse244832,gse256398}.py (archive)"


def log(*a):
    print(datetime.datetime.now().strftime("%H:%M:%S"), *a, flush=True)


def group_matrix(codes, n_keys, n_cells):
    use = codes >= 0
    return sp.csr_matrix((np.ones(use.sum()), (codes[use], np.flatnonzero(use))), shape=(n_keys, n_cells))


def unique_names(sym):
    s = pd.Series(sym)
    return np.where(s.duplicated(keep=False), s + "__" + s.groupby(s).cumcount().astype(str), s)


# ---- GSE202379: stream_rds export ------------------------------------------------------------------------------------
def gse202379():
    e = ROOT / "GSE202379" / "export"
    sym = (e / "genes.txt").read_text().split("\n")[:-1]
    cells = (e / "cells.txt").read_text().split("\n")[:-1]
    meta = pd.read_csv(e / "meta.csv", index_col=0, low_memory=False).reindex(cells)
    cls = meta["cell.annotation"].map(CLASS_202379)
    key = meta["orig.ident"].astype(str) + "|" + cls.astype(str)
    codes, keys = pd.factorize(key.where(cls.notna().to_numpy()))
    p = np.load(e / "counts_p.npy")
    I = np.memmap(e / "counts_i.int32", dtype="<i4", mode="r")
    Xv = np.memmap(e / "counts_x.float32", dtype="<f4", mode="r")
    n_g, n_c = len(sym), len(cells)
    S, depth, ncell = np.zeros((len(keys), n_g)), np.zeros(len(keys)), np.zeros(len(keys), int)
    for c0 in range(0, n_c, CHUNK):
        c1 = min(c0 + CHUNK, n_c)
        a, b = p[c0], p[c1]
        M = sp.csc_matrix((np.asarray(Xv[a:b], np.float64), np.asarray(I[a:b]), p[c0:c1 + 1] - a), shape=(n_g, c1 - c0))
        cc = codes[c0:c1]
        G = group_matrix(cc, len(keys), c1 - c0)
        S += (G @ M.T).toarray()
        depth += G @ np.asarray(M.sum(0)).ravel()
        ncell += np.bincount(cc[cc >= 0], minlength=len(keys))
        log(f"{c1}/{n_c}")
    return keys, S, depth, ncell, np.array(sym), f"{e} (stream_rds export of GSE202379_SeuratObject_AllCells.rds.gz), {n_c} cells"


# ---- GSE289173: QC-passing nuclei of the 48 MTX, stored annotation ---------------------------------------------------
def gse289173():
    w = ROOT / "GSE289173" / "work"
    A = ad.read_h5ad(w / "cells_raw.h5ad")
    obs = pd.read_csv(w / "cells_obs.csv.gz", index_col=0).reindex(A.obs_names)
    cls = obs.cell_class.where(obs.cell_class.ne("unassigned"))
    key = obs["sample"].astype(str) + "|" + cls.astype(str)
    codes, keys = pd.factorize(key.where(cls.notna()))
    G = group_matrix(codes, len(keys), A.n_obs)
    X = A.X.tocsr()
    S = (G @ X).toarray().astype(np.float64)
    depth = np.asarray(G @ X.sum(1)).ravel()
    ncell = np.bincount(codes[codes >= 0], minlength=len(keys))
    return keys, S, depth, ncell, A.var["symbol"].to_numpy().astype(str), f"{w}/cells_raw.h5ad, {A.n_obs} QC-passing nuclei"


# ---- GSE244832: processed MatrixMarket, author clusters labelled by clusters.csv -------------------------------------
def gse244832():
    proc = ROOT / "GSE244832" / "ext" / "processed_files"
    genes_all = pd.read_csv(proc / "hLIVER_genes.csv", header=None)[0].astype(str).to_numpy()
    cells = pd.read_csv(proc / "hLIVER_cells.csv", header=None)[0].astype(str).to_numpy()
    meta = pd.read_csv(proc / "hLIVER_metadata.csv", index_col=0, usecols=[0, 1, 2, 3, 4, 6]).reindex(cells)
    lab = pd.read_csv(ROOT / "GSE244832" / "pseudobulk" / "clusters.csv", index_col=0)["label"]
    lab.index = lab.index.astype(str)
    n_g, n_c = len(genes_all), len(cells)
    is_mt = pd.Series(genes_all).str.startswith("MT-").to_numpy()
    tot, ngen, mt = np.zeros(n_c), np.zeros(n_c, np.int64), np.zeros(n_c)
    Gi, Ci, Xi = [], [], []
    with open(proc / "hLIVER_counts.mtx.gz", "rt") as f:  # plain text despite the name
        line = f.readline()
        assert line.startswith("%%MatrixMarket matrix coordinate")
        while line.startswith("%"):
            line = f.readline()
        hg, hc, nnz = (int(x) for x in line.split())
        assert (hg, hc) == (n_g, n_c)
        seen = 0
        for ch in pd.read_csv(f, sep=" ", header=None, dtype={0: np.int32, 1: np.int32, 2: np.float64}, engine="c",
                              chunksize=20_000_000):
            a = ch.to_numpy()
            g, c, x = a[:, 0].astype(np.int64) - 1, a[:, 1].astype(np.int64) - 1, a[:, 2]
            assert not np.any(x != np.round(x))
            tot += np.bincount(c, weights=x, minlength=n_c)
            ngen += np.bincount(c, minlength=n_c)
            mt += np.bincount(c[is_mt[g]], weights=x[is_mt[g]], minlength=n_c)
            Gi.append(g.astype(np.int32)), Ci.append(c.astype(np.int32)), Xi.append(x.astype(np.float32))
            seen += len(a)
            log(f"{seen}/{nnz}")
    assert seen == nnz
    ok = (ngen >= 200) & (100 * mt / np.maximum(tot, 1) < 5.0)
    cl = meta.seurat_clusters.astype(str).to_numpy()
    cls = pd.Series(cl).map(lab).to_numpy()
    cls = np.where(ok & (cls != "unassigned") & pd.notna(cls), cls, None)
    key = pd.Series(meta["orig.ident"].astype(str).to_numpy()) + "|" + pd.Series(cls)
    codes, keys = pd.factorize(key.where(pd.notna(cls)))
    M = sp.csr_matrix((np.concatenate(Xi), (np.concatenate(Ci), np.concatenate(Gi))), shape=(n_c, n_g))
    del Gi, Ci, Xi
    G = group_matrix(codes, len(keys), n_c)
    S = (G @ M).toarray().astype(np.float64)
    depth = np.bincount(codes[codes >= 0], weights=tot[codes >= 0], minlength=len(keys))
    ncell = np.bincount(codes[codes >= 0], minlength=len(keys))
    return keys, S, depth, ncell, genes_all, f"{proc}/hLIVER_counts.mtx.gz, {n_c} nuclei, {n_g} genes, nnz {nnz}; QC pass {int(ok.sum())}"


# ---- GSE256398: CellBender h5, stored nearest-centroid labels --------------------------------------------------------
def gse256398():
    h5 = ROOT / "GSE256398" / "raw"
    obs = pd.read_csv(ROOT / "GSE256398" / "work" / "cells_obs.csv.gz", index_col=0)
    fs = {}
    for f in sorted(os.listdir(h5)):
        if f.endswith("_CB_raw_feature_bc_matrix_filtered.h5"):
            s = f.split("_")[1]
            if s in SUBSET_256398:
                fs[s] = h5 / f
    assert set(fs) == set(SUBSET_256398)
    S, depth, ncell, keys, sym0 = [], [], [], [], None
    for s, p in fs.items():
        with h5py.File(p, "r") as f:
            m = f["matrix"]
            n_g, n_c = (int(x) for x in m["shape"][:])
            data = m["data"][:]
            assert not np.any(data != np.round(data))
            M = sp.csc_matrix((data.astype(np.float32), m["indices"][:], m["indptr"][:]), shape=(n_g, n_c)).T.tocsr()
            sym = m["features"]["name"][:].astype(str)
            keep = m["features"]["feature_type"][:].astype(str) == "Gene Expression"
            bc = m["barcodes"][:].astype(str)
        M, sym = M[:, keep], sym[keep]
        if sym0 is None:
            sym0 = sym
        assert np.array_equal(sym, sym0)
        o = obs[obs["sample"] == s]
        idx = pd.Series(np.arange(len(bc)), index=s + ":" + bc).reindex(o.index).to_numpy()
        cls = o.cell_class.to_numpy()
        tot = np.asarray(M.sum(1)).ravel()
        for c in sorted(set(cls) - {"unassigned"}):
            i = idx[cls == c]
            S.append(np.asarray(M[i].sum(0)).ravel())
            depth.append(tot[i].sum())
            ncell.append(len(i))
            keys.append(f"{s}|{c}")
        log(s)
    return np.array(keys), np.array(S, np.float64), np.array(depth), np.array(ncell), sym0, f"{h5} (17 CellBender h5), labels {ROOT}/GSE256398/work/cells_obs.csv.gz"


STUDY = {"GSE202379": gse202379, "GSE289173": gse289173, "GSE244832": gse244832, "GSE256398": gse256398}


def main(gse):
    keys, S, depth, ncell, sym, source = STUDY[gse]()
    out = ROOT / gse / "pseudobulk_genome"
    out.mkdir(exist_ok=True)
    panel = ad.read_h5ad(ROOT / gse / "pseudobulk" / "pseudobulk.h5ad")
    po = panel.obs.copy()
    pk = po.donor_id.astype(str) + "|" + po.cell_type.astype(str)
    # checks against the panel pseudobulk
    assert len(keys) == len(pk), (len(keys), len(pk))
    pos = pd.Series(np.arange(len(keys)), index=list(keys))
    assert set(pk) == set(keys), "group keys differ"
    row = pos[pk].to_numpy()  # genome row of each panel row
    dn = int(np.abs(ncell[row] - po.n_cells.to_numpy()).max())
    dd = float(np.abs(depth[row] - po.depth.to_numpy()).max())
    # panel genes: legacy took the last duplicate of a symbol (GSE202379) or the first (others); accept any column of the symbol
    cols = pd.Series(np.arange(len(sym)), index=sym)
    X = np.asarray(panel.X.toarray() if hasattr(panel.X, "toarray") else panel.X, np.float64)
    dg, fails = 0.0, []
    for j, g in enumerate(panel.var_names):
        cand = next((s for s in (g,) + ALIAS.get(g, ()) if s in cols.index), None)
        c = np.atleast_1d(cols[cand].to_numpy() if hasattr(cols[cand], "to_numpy") else cols[cand])
        d = min(float(np.abs(S[row][:, k] - X[:, j]).max()) for k in c)
        dg = max(dg, d)
        if d > 0:
            fails.append(g)
    log(f"check {gse}: groups {len(keys)} = {len(pk)}; max |d n_cells| {dn}; max |d depth| {dd}; panel genes "
        f"{len(panel.var_names)} max |d counts| {dg}; fails {fails}")
    if dn or dg or dd > 1e-3 or fails:
        sys.exit("twin check failed")
    o = po.reset_index(drop=True)
    o["n_cells"], o["depth"] = ncell[row], depth[row]
    o.index = o.index.astype(str)
    A = ad.AnnData(X=sp.csr_matrix(S[row].astype(np.float32)), obs=o,
                   var=pd.DataFrame(dict(feature_name=sym), index=unique_names(sym)))
    f = out / "pseudobulk.h5ad"
    A.write_h5ad(f)
    sha = hashlib.sha256(f.read_bytes()).hexdigest()
    (out / "PROVENANCE.md").write_text(
        f"# All-gene pseudobulk of {gse} (twin of ../pseudobulk, 68-gene panel)\n"
        f"- Built {datetime.date.today()} by `paper/exploratory/A479_disease_scan/scripts/build_masld_genome.py {gse}` "
        f"(analysis repo), repeating the grouping of the legacy {SCRIPTS} without the gene panel.\n"
        f"- Source: {source}.\n"
        f"- {len(keys)} sample x class groups (same keys and order as ../pseudobulk, obs copied), {int(ncell.sum())} cells, "
        f"{len(sym)} genes (X sparse float32 counts; `feature_name` = symbol, duplicated symbols suffixed in var_names).\n"
        f"- Check vs the panel pseudobulk: group set equal; max |d n_cells| {dn}; max |d depth| {dd:.3g}; "
        f"all {len(panel.var_names)} panel genes max |d counts| {dg}.\n"
        f"- sha256 pseudobulk.h5ad {sha}\n")
    log(A, sha)


if __name__ == "__main__":
    main(sys.argv[1])
