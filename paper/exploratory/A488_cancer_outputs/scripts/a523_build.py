"""A523 Part B build (BLIND: counts, cell numbers, depth and structural checks only; no clock statistic of any kind).

A486-format random half-splits of four independent breast-tumour sources, plus the stromal anchor table of A441, for
`a488.py` (read with `A486_CACHE=<this cache>`, see `a488.py`):
  Bassez 2021 (3CA copy, Pre-treatment samples), Wu 2021 GSE176078, Pal 2021 GSE161529, Navin TNBC (CELLxGENE 6f9de485).
Units (class per cell = author label; Pal: authors' tumour clusters for malignant, A388 marker rule for stroma, as A426):
  cancer = author malignant cells; fibroblast, endothelial, mural (the mural class exists in Wu, Pal, Navin; not in Bassez).
Halves: as A486 `build.py` (same `coin`, seed 486, unit index; per patient x unit x half genome-wide summed counts under
canonical symbols, cells, depth, median UMI); the >= 50 cells per half rule is applied at load (`a486.load`), as in A486.
Anchors: whole-patient pseudobulk per stromal class (A441 `anchors.parquet` format: META + the 14 clock genes + cancer), >= 50 cells.
Sample rule (A149, as A426): sample median UMI >= 1,500. Patients: `<source>|<patient>`.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A488_cancer_outputs/scripts/a523_build.py --only bassez2021
    ... --only GSE176078 | GSE161529 | Navin     then    a523_build.py --finalize   (dedup, anchors, donors.csv, counts.csv)
"""
from __future__ import annotations

import argparse
import gc
import sys
import subprocess
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
A401 = PAPER / "exploratory/A401_cancer_timekeeping"
for p in (PAPER / "exploratory/A486_cell_synchrony/scripts", A401 / "scripts", A401 / "build_a426", PAPER / "exploratory/A170_sc_breast_er/scripts",
          PAPER / "common/datasets", PAPER):
    sys.path.insert(0, str(p))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

import a401 as U  # noqa: E402
import build as B486  # noqa: E402  (A486 build: coin, UNITS)
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

OUT = HERE.parents[1] / "output/a523"
CACHE = OUT / "cache"
DATA = U.DATA
CANCER = "BRCA"
MIN_UMI, MIN_ANCHOR = 1500, 50
KEEP = ("malignant", "fibroblast", "endothelial", "mural")
UNIT_OF = {"malignant": "cancer", "fibroblast": "fibroblast", "endothelial": "endothelial", "mural": "mural"}
HALF_UNITS = ("cancer", "fibroblast")  # the units a488 reads
SOURCES = ("bassez2021", "GSE176078", "GSE161529", "Navin")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- readers: yield (patient, stratum, X cells x genes csr of the KEEP cells, symbols, per-cell UMI, class, sample median UMI) ----

def read_bassez():
    root = DATA / "bassez2021_3ca/raw"
    raw = root / "Data_Bassez2021_Breast"
    genes = pd.read_csv(raw / "Genes.txt", header=None)[0].str.strip('"').to_numpy()
    cells = pd.read_csv(raw / "Cells.csv", usecols=["cell_name", "sample", "cell_type", "timepoint"], keep_default_na=False)
    comp = cells.cell_type.map({"Malignant": "malignant", "Fibroblast": "fibroblast", "Endothelial": "endothelial"})
    sel = (comp.notna() & (cells.timepoint == "Pre")).to_numpy()
    pos = np.full(len(cells), -1)
    pos[sel] = np.arange(sel.sum())
    pre = (cells.timepoint == "Pre").to_numpy()
    umi, gl, cl, vl = np.zeros(len(cells)), [], [], []
    proc = subprocess.Popen(["tar", "-xzOf", str(root / "Data_Bassez2021_Breast.tar.gz"), "--wildcards", "*Exp_data_UMIcounts.mtx"],
                            stdout=subprocess.PIPE)  # the mtx streamed (parsed only, never executed)
    f = proc.stdout
    line = f.readline()
    while line.startswith(b"%"):
        line = f.readline()
    ng, nc, nnz = map(int, line.split())
    assert ng == len(genes) and nc == len(cells), (ng, nc)
    done = 0
    for ch in pd.read_csv(f, sep=" ", header=None, dtype=np.int32, chunksize=20_000_000):
        g, c, v = ch[0].to_numpy(np.int64) - 1, ch[1].to_numpy(np.int64) - 1, ch[2].to_numpy()
        umi += np.bincount(c, weights=v, minlength=nc)
        k = pos[c] >= 0
        gl.append(g[k].astype(np.int32)); cl.append(pos[c][k].astype(np.int32)); vl.append(v[k].astype(np.float32))
        done += len(ch)
        log(f"Bassez: {done / 1e6:.0f}M / {nnz / 1e6:.0f}M entries")
    assert proc.wait() == 0 and done == nnz
    X = sp.csr_matrix((np.concatenate(vl), (np.concatenate(cl), np.concatenate(gl))), shape=(sel.sum(), len(genes)))
    del gl, cl, vl
    smp = cells["sample"].to_numpy()
    med = pd.Series(umi[pre]).groupby(smp[pre]).median()  # all cells of the Pre sample
    csel, usel, psel = comp.to_numpy()[sel], umi[sel], smp[sel]
    for p in sorted(set(psel)):
        i = np.flatnonzero(psel == p)
        yield p, "bassez2021|10x", X[i], genes, usel[i], csel[i], float(med[p])


def read_wu():
    import build_breast as BR  # A426 R1 constants
    import prep_a170 as P
    meta = pd.read_csv(P.WU / "metadata.csv", index_col=0)
    bc = pd.read_csv(P.WU / "count_matrix_barcodes.tsv", header=None)[0].to_numpy()
    genes = pd.read_csv(P.WU / "count_matrix_genes.tsv", header=None)[0].to_numpy()
    meta = meta.reindex(bc)
    pat = meta["orig.ident"].to_numpy()
    cls = meta.celltype_major.map(BR.WU_MAP).to_numpy(object)
    sel = np.isin(cls, KEEP)
    pos = np.full(len(bc), -1)
    pos[sel] = np.arange(sel.sum())
    umi, gl, cl, vl, n = np.zeros(len(bc)), [], [], [], 0
    for ch in pd.read_csv(P.WU / "count_matrix_sparse.mtx", sep=" ", skiprows=2, header=None, chunksize=20_000_000,
                          dtype={0: np.int64, 1: np.int64, 2: np.float64}):
        g, c, v = ch[0].to_numpy() - 1, ch[1].to_numpy() - 1, ch[2].to_numpy()
        umi += np.bincount(c, weights=v, minlength=len(bc))
        k = pos[c] >= 0
        gl.append(g[k].astype(np.int32)); cl.append(pos[c][k].astype(np.int32)); vl.append(v[k].astype(np.float32))
        n += len(ch)
        log(f"Wu: {n / 1e6:.0f}M entries")
    X = sp.csr_matrix((np.concatenate(vl), (np.concatenate(cl), np.concatenate(gl))), shape=(sel.sum(), len(genes)))
    del gl, cl, vl
    med = meta.groupby("orig.ident").nCount_RNA.median()
    psel, csel, usel = pat[sel], cls[sel], umi[sel]
    for p in sorted(set(psel)):
        i = np.flatnonzero(psel == p)
        yield p, "GSE176078|Wu", X[i], genes, usel[i], csel[i], float(med[p])


def read_pal():
    import prep_a170 as P
    from cancer_common.compartments import marker_compartments
    import zipfile
    z = zipfile.ZipFile(P.PAL_ZIP)
    for obj, (er, tum) in P.PAL_OBJ.items():
        md = P.R.read_rds(P.D / f"GSE161529/figshare17058077/SeuratObject_{obj}.rds")["meta.data"]
        vals = dict(zip(list(md["names"].data), md.data))
        cells = pd.DataFrame({"group": P.fac(vals["group"]), "cluster": P.fac(vals["seurat_clusters"]).astype(int)}, index=list(md["row.names"].data))
        for g, d in cells.groupby("group"):
            bc, sym, gi, ci, v = P.read10x(z, g.replace("_", "-"))
            pos = pd.Series(np.arange(len(bc)), index=[f"{g}_{b}" for b in bc])[d.index].to_numpy()
            X = sp.csr_matrix((v, (ci, gi)), shape=(len(bc), len(sym)))[pos]
            umi = np.asarray(X.sum(1)).ravel()
            comp = np.asarray(marker_compartments(X, sym, umi)).astype(object)
            comp[d.cluster.isin(tum).to_numpy()] = "malignant"
            k = np.flatnonzero(np.isin(comp, KEEP))
            log(f"Pal {obj} {g}: {len(d)} cells")
            yield g, "GSE161529|Pal", X[k].astype(np.float32), sym, umi[k], comp[k], float(np.median(umi))


def read_navin():
    import build_navin as BN
    import h5py
    with h5py.File(BN.H5, "r") as f:
        o = f["obs"]
        donor, ctype, assay = BN.cat(o, "donor_id"), BN.cat(o, "author_cell_type"), BN.cat(o, "assay")
        sym = np.array([s.decode() for s in f["raw/var/gene_symbols"][:]])
        rx = f["raw/X"]
        indptr = rx["indptr"][:]
        for d in pd.unique(donor):
            i = np.flatnonzero(donor == d)
            assert (np.diff(i) == 1).all(), "donor block not contiguous"
            r0, r1 = i[0], i[-1] + 1
            s0, s1 = indptr[r0], indptr[r1]
            X = sp.csr_matrix((rx["data"][s0:s1], rx["indices"][s0:s1], indptr[r0:r1 + 1] - s0), shape=(r1 - r0, len(sym)))
            umi = np.asarray(X.sum(1)).ravel()
            comp = np.array([BN.AUTHOR.get(x, "unassigned") for x in ctype[i]], dtype=object)
            k = np.flatnonzero(np.isin(comp, KEEP))
            yield d, f"Navin|{assay[i[0]]}", X[k].astype(np.float32), sym, umi[k], comp[k], float(np.median(umi))


READERS = {"bassez2021": read_bassez, "GSE176078": read_wu, "GSE161529": read_pal, "Navin": read_navin}


# ---- build ---------------------------------------------------------------------------------------------------------------------

def build_source(source):
    warnings.filterwarnings("ignore")
    ids, names, acc, skipped = {}, [], {}, []
    strat = {}
    for patient, stratum, X, sym, umi, comp, med in READERS[source]():
        if med < MIN_UMI:
            skipped.append(dict(patient=patient, median_umi=med))
            continue
        gi = []
        for s in sym:
            c = canonical(str(s))
            if c not in ids:
                ids[c] = len(names)
                names.append(c)
            gi.append(ids[c])
        gi = np.array(gi)
        Pm = sp.csr_matrix((np.ones(len(gi)), (np.arange(len(gi)), gi)), shape=(len(gi), len(names)))
        X = sp.csr_matrix(X)
        strat[patient] = stratum
        for cl in KEEP:
            i = np.flatnonzero(comp == cl)
            if len(i):
                d = acc.setdefault((patient, UNIT_OF[cl]), dict(X=[], umi=[]))
                d["X"].append((X[i] @ Pm).tocsr().astype(np.float32))
                d["umi"].append(np.asarray(umi, float)[i])
        gc.collect()
    n = len(names)
    clock = [g for g in (canonical(x) for x in U.BASE.genes)]
    cidx = [ids.get(g, -1) for g in clock]
    rows, pats, anchors = [], [], []
    for (p, u), d in acc.items():
        for k in range(len(d["X"])):
            d["X"][k].resize((d["X"][k].shape[0], n))
        Xp, umi = sp.vstack(d["X"]).tocsr(), np.concatenate(d["umi"])
        donor = f"{source}|{p}"
        if u in ("fibroblast", "endothelial", "mural") and Xp.shape[0] >= MIN_ANCHOR:
            tot = np.asarray(Xp.sum(0)).ravel()
            anchors.append(dict(donor=donor, compartment=f"tumour:{u}", stratum=strat[p], n_cells=Xp.shape[0], depth=float(umi.sum()),
                                **{g: float(tot[j]) if j >= 0 else np.nan for g, j in zip(U.BASE.genes, cidx)}, cancer=CANCER))
        if u not in HALF_UNITS:
            continue
        a = B486.coin(donor, u, Xp.shape[0])
        pats.append(dict(source=source, patient=p, donor=donor, cancer=CANCER, unit=u, n_cells=Xp.shape[0], n_A=int(a.sum()),
                         n_B=int((~a).sum()), depth=float(umi.sum()), median_umi=float(np.median(umi)),
                         cancer_def="author_malignant" if u == "cancer" else "author_or_marker"))
        for h, m in (("A", a), ("B", ~a)):
            i = np.flatnonzero(m)
            if len(i):
                rows.append((dict(donor=donor, unit=u, half=h, stratum=strat[p], n_cells=len(i), depth=float(umi[i].sum()),
                                  median_umi=float(np.median(umi[i]))), np.asarray(Xp[i].sum(0)).ravel().astype(np.float32)))
    CACHE.mkdir(parents=True, exist_ok=True)
    G = pd.concat([pd.DataFrame([m for m, _ in rows]), pd.DataFrame(np.vstack([v for _, v in rows]), columns=names)], axis=1)
    G.to_parquet(CACHE / f"half_{source}.parquet")
    pd.DataFrame(pats).to_csv(CACHE / f"half_{source}_patients.csv", index=False)
    pd.DataFrame(anchors).to_parquet(CACHE / f"anchors_{source}.parquet")
    pd.DataFrame(skipped, columns=["patient", "median_umi"]).to_csv(CACHE / f"skipped_{source}.csv", index=False)
    log(f"{source}: {len(set(r[0]['donor'] for r in rows))} patients with halves, {len(anchors)} anchor rows, {len(skipped)} samples below median UMI")


# ---- finalize: dedup, anchors, donors, counts -----------------------------------------------------------------------------------

def a488_patients() -> pd.DataFrame:
    """Patients of A488 = those with A486 half files (all units), with their A441 cancer."""
    d = pd.read_csv(A401 / "output/a441/cache/donors.csv")
    srcs = {f.name[len("half_"):-len("_patients.csv")] for f in (PAPER / "exploratory/A486_cell_synchrony/output/cache").glob("half_*_patients.csv")}
    return d[d.source.isin(srcs)]


def finalize():
    pats = pd.concat([pd.read_csv(CACHE / f"half_{s}_patients.csv") for s in SOURCES if (CACHE / f"half_{s}_patients.csv").exists()], ignore_index=True)
    ok = pats.assign(ok=(pats.n_A >= 50) & (pats.n_B >= 50))
    # ---- dedup: origin-key / normalised-id rule of A401 (`a401.dedup`), against A488's patients and between the four sources
    ours = pats.drop_duplicates("donor")[["donor", "source"]].assign(priority=9)
    ref = a488_patients()[["donor", "source"]].assign(priority=0)
    allp = pd.concat([ref, ours], ignore_index=True)
    allp["cancer"] = CANCER
    allp["id"] = allp.donor.str.split("|", n=1).str[1]
    allp["nid"] = allp.id.map(U.norm_id)
    allp["family"] = allp.cancer.map(U.family)
    drop, rec = U.dedup(allp)
    drop = drop & set(ours.donor)
    rec = pd.DataFrame(rec, columns=["removed", "kept", "cancer", "reason"])
    rec = rec[rec.removed.isin(drop)]
    rec.to_csv(OUT / "dedup.csv", index=False)
    log(f"dedup removed {len(drop)} of {len(ours)} candidate patients")
    # ---- structural overlap checks that ids cannot show (reported, not used for removal)
    idc = allp[allp.donor.isin(set(ours.donor)) & ~allp.nid.map(lambda x: bool(U.GENERIC_ID.match(x)) or len(x) < 5)]
    pats = pats[~pats.donor.isin(drop)]
    ok = pats.assign(ok=(pats.n_A >= 50) & (pats.n_B >= 50))
    good = ok[ok.ok]
    # ---- anchors and donors
    A = pd.concat([pd.read_parquet(CACHE / f"anchors_{s}.parquet") for s in SOURCES if (CACHE / f"anchors_{s}.parquet").exists()], ignore_index=True)
    A = A[~A.donor.isin(drop)].reset_index(drop=True)
    A.to_parquet(CACHE / "anchors.parquet")
    donors = pats.drop_duplicates("donor")[["donor", "source", "cancer"]]
    donors.to_csv(CACHE / "donors.csv", index=False)
    # ---- counts
    ann = A.groupby(["donor", "compartment"]).size().unstack(fill_value=0) > 0
    rows = []
    for (s, u), g in good.groupby(["source", "unit"]):
        d = g.donor.unique()
        has2 = (ann.reindex(d, fill_value=False).sum(axis=1) >= 2)
        rows.append(dict(source=s, unit=u, patients_all=int(pats[(pats.source == s) & (pats.unit == u)].donor.nunique()), patients_ge50_per_half=len(g),
                         median_cells_per_half=float(((g.n_A + g.n_B) / 2).median()), median_cells_total=float(g.n_cells.median()),
                         median_depth_total=float(g.depth.median()), patients_with_2plus_anchor_classes=int(has2.sum())))
    T = pd.DataFrame(rows)
    tot = []
    for u, g in good.groupby("unit"):
        d = g.donor.unique()
        has2 = (ann.reindex(d, fill_value=False).sum(axis=1) >= 2)
        tot.append(dict(source="ALL_after_dedup", unit=u, patients_all=int(pats[pats.unit == u].donor.nunique()), patients_ge50_per_half=len(g),
                        median_cells_per_half=float(((g.n_A + g.n_B) / 2).median()), median_cells_total=float(g.n_cells.median()),
                        median_depth_total=float(g.depth.median()), patients_with_2plus_anchor_classes=int(has2.sum())))
    T = pd.concat([T, pd.DataFrame(tot)], ignore_index=True)
    T.to_csv(OUT / "counts.csv", index=False)
    cls = A.groupby("compartment").donor.nunique().rename("anchor_patients_ge50_cells")
    cls.to_csv(OUT / "anchor_counts.csv")
    pd.set_option("display.width", 250)
    log("counts\n" + T.round(0).to_string(index=False) + "\n" + cls.to_string())
    c = good[good.unit == "cancer"].donor.unique()
    c2 = [d for d in c if ann.reindex([d], fill_value=False).sum(axis=1).iloc[0] >= 2]
    log(f"cancer-cell patients with >= 50 cells per half: {len(c)}; also with >= 2 anchor classes: {len(c2)} (registered threshold 30)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=SOURCES)
    ap.add_argument("--finalize", action="store_true")
    a = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    if a.only:
        build_source(a.only)
    if a.finalize:
        finalize()
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
