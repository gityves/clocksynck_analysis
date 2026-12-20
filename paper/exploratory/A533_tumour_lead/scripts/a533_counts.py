"""A533 stage 2 (counts): stream the scBaseCount 2026-01-12 Velocyto h5ad of each labelled SRX, sum `spliced`, `unspliced`
and `ambiguous` over the barcode-matched cells of each compartment (cancer, fibroblast, endothelial), keep the sums, delete
the h5ad.  Resumable (one npz + json per SRX in $SCCC_DATA/scbasecount_a533/srx/).  Parse only: the downloads are never
executed.  No statistic relating patients through clock genes is computed.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A533_tumour_lead/scripts/a533_counts.py --studies SRP567887 GSE160269 --jobs 4
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUTD = DATA / "scbasecount_a533"
TMP = DATA / "tmp" / "a533"
URL = "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2026-01-12/h5ad/Velocyto/Homo_sapiens/{}.h5ad"
COMPS = ("cancer", "fibroblast", "endothelial")
LAYERS = ("spliced", "unspliced", "ambiguous")
BC = re.compile(r"[ACGT]{16}")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def bare(x):
    m = BC.findall(str(x))
    return m[-1] if m else None


def work(job):
    srx, lab_path = job
    sdir = OUTD / "srx"
    if (sdir / f"{srx}.json").exists():
        return srx, "cached"
    lab = pd.read_parquet(lab_path)
    lab = lab[lab.srx == srx].drop_duplicates("barcode")
    f = TMP / f"{srx}.h5ad"
    t0 = time.time()
    for k in range(5):
        r = subprocess.run(["curl", "-sS", "--fail", "-o", str(f), URL.format(srx)], capture_output=True, text=True)
        if r.returncode == 0:
            break
        time.sleep(5 * (k + 1))
    else:
        return srx, f"download failed: {r.stderr[:200]}"
    size = f.stat().st_size
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 24), b""):
            h.update(ch)
    import anndata as ad
    a = ad.read_h5ad(f)
    bcs = pd.Index([bare(x) for x in a.obs_names])
    pos = bcs.get_indexer(lab.barcode)
    ok = pos >= 0
    n_vel = a.n_obs
    meta = dict(srx=srx, patient=str(lab.patient.iloc[0]), chem=str(lab.chem.iloc[0]), n_vel_cells=int(n_vel),
                n_vel_dup_barcode=int(bcs.duplicated().sum()), n_labelled=len(lab), n_matched=int(ok.sum()),
                sha256=h.hexdigest(), size_bytes=size, url=URL.format(srx), mal=str(lab.mal.iloc[0]),
                n_vars=int(a.n_vars), downloaded=time.strftime("%F"))
    meta["var_hash"] = hashlib.sha1("|".join(a.var_names).encode()).hexdigest()
    g = OUTD / "genes.parquet"
    if not g.exists():
        pd.DataFrame({"gene_id": a.var_names, "symbol": a.var["gene_symbols"].astype(str).to_numpy()}).to_parquet(g)
    blocks = []
    for c in COMPS:
        m = lab.label.to_numpy() == c
        meta[f"n_labelled_{c}"] = int(m.sum())
        meta[f"n_matched_{c}"] = int((m & ok).sum())
        idx = pos[m & ok]
        ind = sp.csr_matrix((np.ones(len(idx)), (np.zeros(len(idx), int), idx)), shape=(1, n_vel))
        for L in LAYERS:
            M = a.layers[L]
            M = M.tocsr() if sp.issparse(M) else sp.csr_matrix(M)
            s = (ind @ M).astype(np.float64)
            blocks.append(s)
            meta[f"umi_{c}_{L}"] = float(s.sum())
    sp.save_npz(sdir / f"{srx}.npz", sp.vstack(blocks).tocsr(), compressed=True)
    (sdir / f"{srx}.json").write_text(json.dumps(meta))
    del a
    f.unlink()
    return srx, f"ok matched {meta['n_matched']}/{meta['n_labelled']} of {n_vel} velocyto cells {time.time()-t0:.0f}s {size/1e6:.0f} MB"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--studies", nargs="+", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    TMP.mkdir(parents=True, exist_ok=True)
    (OUTD / "srx").mkdir(parents=True, exist_ok=True)
    hits = set(pd.read_csv(Path(__file__).resolve().parents[1] / "output/inventory/hits.csv").srx_accession)
    for s in a.studies:
        p = OUTD / "labels" / f"{s}.parquet"
        lab = pd.read_parquet(p, columns=["srx"])
        todo = sorted(set(lab.srx) & hits)
        log(f"{s}: {lab.srx.nunique()} labelled SRX, {len(todo)} in scBaseCount Velocyto")
        t0, n = time.time(), 0
        with Pool(min(a.jobs, 4)) as pool:
            for srx, msg in pool.imap_unordered(work, [(x, p) for x in todo]):
                n += 1
                log(f"  [{n}/{len(todo)}] {srx} {msg}")
        log(f"{s}: done {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
