"""GSE266265 (endometrium, endometriosis): donor x class group pseudobulk of EVERY gene (twin of the 68-gene build).

Same rules and cell grouping as the legacy `desync/19_endometrium/scripts/build_endometrium.py` (donor = sample, class = author
`AnnotationMain`, condition = `EndometriosisStatus`, stratum = menstrual phase written into `assay`, grade); only the gene
selection differs: all genes of the `stream_rds.py` export, sparse. Run with `python -I` (derived from downloaded data).

    python -I build_endometrium_genome.py EXPORT_DIR OUT_DIR
"""

import datetime
import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

CHUNK = 20_000
PHASE = {"proliferative": "proliferative", "secretory": "secretory"}
STATUS = {"CTL": "control", "Endo": "endometriosis"}


def main(export, out):
    export, out = Path(export), Path(out)
    chk = json.loads((export / "x_check.json").read_text())
    sym = (export / "genes.txt").read_text().split("\n")[:-1]
    cells = (export / "cells.txt").read_text().split("\n")[:-1]
    meta = pd.read_csv(export / "meta.csv", index_col=0, low_memory=False).reindex(cells)
    phase = meta.MenstrualCyclePhase_main.astype(str).map(PHASE).fillna("other")
    key = (meta["sample"].astype(str) + "|" + meta.EndometriosisStatus.astype(str).map(STATUS) + "|" +
           meta.AnnotationMain.astype(str) + "|" + phase + "|" + meta.EndometriosisGrade.astype(str))
    ok = meta.AnnotationMain.notna().to_numpy() & key.notna().to_numpy()
    codes, keys = pd.factorize(key.where(ok))
    p = np.load(export / "counts_p.npy")
    I = np.memmap(export / "counts_i.int32", dtype="<i4", mode="r")
    Xv = np.memmap(export / "counts_x.float32", dtype="<f4", mode="r")
    n_g, n_c = len(sym), len(cells)
    S, depth, ncell = np.zeros((len(keys), n_g)), np.zeros(len(keys)), np.zeros(len(keys), int)
    for c0 in range(0, n_c, CHUNK):
        c1 = min(c0 + CHUNK, n_c)
        a, b = p[c0], p[c1]
        M = sp.csc_matrix((np.asarray(Xv[a:b], np.float64), np.asarray(I[a:b]), p[c0:c1 + 1] - a), shape=(n_g, c1 - c0))
        cc = codes[c0:c1]
        use = cc >= 0
        G = sp.csr_matrix((np.ones(use.sum()), (cc[use], np.flatnonzero(use))), shape=(len(keys), c1 - c0))
        S += (G @ M.T).toarray()
        depth += G @ np.asarray(M.sum(0)).ravel()
        ncell += np.bincount(cc[use], minlength=len(keys))
        print(f"{c1}/{n_c}", flush=True)
    obs = pd.DataFrame([k.split("|") for k in keys], columns=["donor_id", "tissue", "cell_type", "phase", "grade"])
    obs["tissue_general"], obs["assay"] = "endometrium", "10x|" + obs.phase
    obs["disease"] = obs.tissue.map({"control": "normal", "endometriosis": "endometriosis"})
    obs["n_cells"], obs["depth"] = ncell, depth
    A = ad.AnnData(X=sp.csr_matrix(S.astype(np.float32)), obs=obs, var=pd.DataFrame(dict(feature_name=sym), index=sym))
    A.var_names_make_unique()
    out.mkdir(parents=True, exist_ok=True)
    A.write_h5ad(out / "pseudobulk.h5ad")
    d = obs.drop_duplicates("donor_id")[["donor_id", "disease", "grade", "phase"]]
    d.to_csv(out / "donors.csv", index=False)
    sha = hashlib.sha256((out / "pseudobulk.h5ad").read_bytes()).hexdigest()
    (out / "PROVENANCE.md").write_text(
        f"# All-gene pseudobulk of GSE266265 (endometrium, endometriosis)\n- Built {datetime.date.today()} by "
        f"`paper/exploratory/A479_disease_scan/scripts/build_endometrium_genome.py` (rules of the legacy `build_endometrium.py`, "
        f"all genes kept) from {export} (`stream_rds.py` export of GSE266265_EndoAtlas.rds, counts of assay "
        f"{(export / 'assays.txt').read_text().split()[0]}).\n- Matrix {n_g} genes x {n_c} cells, nnz {p[-1]}; "
        f"non-integer values {chk['nonint']}, max {chk['max']}.\n- Donors {d.donor_id.nunique()} "
        f"({(d.disease == 'normal').sum()} control); {len(keys)} donor x class rows.\n- sha256 pseudobulk.h5ad {sha}\n")
    print(A)


if __name__ == "__main__":
    main(*sys.argv[1:])
