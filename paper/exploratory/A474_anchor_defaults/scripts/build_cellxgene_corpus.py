"""Corpus of author-written cell-type / tissue labels paired with curated ontology terms (CELLxGENE Discover).

For every public dataset of the curation API, the H5AD is opened remotely (HTTP range requests through fsspec) and
ONLY the `obs` group is read (categorical columns: categories + codes; both the current and the legacy
`obs/__categories` encodings). Nothing else is downloaded; no clocksync import, no resolver evaluation.

Per dataset
  * curated labels: cell_type / tissue with their ontology ids (one row per unique term, kinds `curated_*`);
  * author columns: every other categorical column with 2-1000 categories, not a schema/QC/batch-like name and not
    ending in `_ontology_term_id`. Each is cross-tabulated against cell_type_ontology_term_id (kept as `cell_type`
    when the cell-weighted purity, i.e. sum of majority-term cells / labelled cells, is >= 0.6) and, if not kept,
    against tissue_ontology_term_id (kept as `tissue` when purity >= 0.8 and >= 2 distinct majority terms).
  * datasets whose estimated obs transfer exceeds ~200 MB or whose read exceeds 5 min are skipped.

Output (--out): labels.csv.gz, datasets.csv, failures.csv (PROVENANCE.md is written by hand afterwards).
Run:  python -I build_cellxgene_corpus.py --workers 8 [--limit N]
"""
import argparse
import csv
import gzip
import json
import re
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

API = "https://api.cellxgene.cziscience.com/curation/v1/datasets"
OUT = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/cellxgene_labels"
MAX_BYTES = 200e6
MAX_SECONDS = 300
EXCL_TOKENS = {"assay", "assays", "disease", "diseases", "sex", "gender", "self", "ethnicity", "development",
               "stage", "donor", "donors", "suspension", "organism", "batch", "batches", "sample", "samples",
               "library", "libraries", "individual", "individuals", "patient", "patients", "run", "runs", "lane",
               "chemistry", "phase", "age", "condition", "conditions", "cycle", "cdr3", "clonotype", "clone",
               "barcode", "well", "oligo", "plate", "tcr", "bcr"}
EXCL_NAMES = {"cell_type", "tissue", "tissue_type", "is_primary_data", "observation_joinid", "tissue_general",
              "cell_type_ontology_term_id", "tissue_ontology_term_id"}
FIELDS = ["dataset_id", "collection_id", "organism", "column", "kind", "label", "n_cells", "majority_term",
          "majority_term_label", "purity", "second_term", "second_share", "tissue_type"]


class Skip(Exception):
    pass


def name_excluded(col):
    c = col.lower()
    if c in EXCL_NAMES or c.endswith("_ontology_term_id"):
        return True
    toks = set(re.split(r"[^a-z0-9]+", c))
    return bool(toks & EXCL_TOKENS)


def _str(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)


def read_cat(obs, col):
    """Return (categories, codes dataset) of categorical column or None."""
    node = obs[col]
    import h5py
    if isinstance(node, h5py.Group):
        if node.attrs.get("encoding-type", "") != "categorical" or "categories" not in node:
            return None
        return node["categories"], node["codes"]
    if "__categories" in obs and col in obs["__categories"]:
        return obs["__categories"][col], node
    return None


def process(ds):
    """Read obs of one dataset; return (rows, n_author_kept, status)."""
    import fsspec
    import h5py
    t0 = time.time()
    url = next(a["url"] for a in ds["assets"] if a["filetype"] == "H5AD")
    org = ds["organism"][0]["label"] if ds.get("organism") else ""
    rows = []
    with fsspec.open(url, block_size=2 ** 20, cache_type="blockcache").open() as fh, h5py.File(fh, "r") as f:
        obs = f["obs"]
        cols = [c for c in obs.keys() if c != "__categories"]
        ncell = ds["cell_count"]
        # standard columns
        std = {}
        for c in ["cell_type_ontology_term_id", "cell_type", "tissue_ontology_term_id", "tissue", "tissue_type"]:
            if c in obs:
                rc = read_cat(obs, c)
                if rc is not None:
                    std[c] = rc
        if "cell_type_ontology_term_id" not in std or "cell_type" not in std:
            raise ValueError("no curated cell_type columns")
        cand = []
        for c in cols:
            if name_excluded(c):
                continue
            rc = read_cat(obs, c)
            if rc is None:
                continue
            ncat = rc[0].shape[0]
            if 2 <= ncat <= 1000:
                cand.append((c, rc))
        est = sum(rc[1].shape[0] * rc[1].dtype.itemsize for _, rc in cand) \
            + sum(rc[1].shape[0] * rc[1].dtype.itemsize for rc in std.values())
        if est > MAX_BYTES:
            raise Skip("skipped_size:%d MB" % (est / 1e6))

        def codes(rc):
            if time.time() - t0 > MAX_SECONDS:
                raise Skip("skipped_time")
            return rc[1][:].astype(np.int64)

        def term_names(idc, namec, ids, names):
            u, first = np.unique(idc[idc >= 0], return_index=True)
            pos = np.flatnonzero(idc >= 0)[first]
            return {ids[k]: (names[namec[p]] if namec[p] >= 0 else "") for k, p in zip(u, pos)}

        out = {}
        for kind, idn, nn in [("cell_type", "cell_type_ontology_term_id", "cell_type"),
                              ("tissue", "tissue_ontology_term_id", "tissue")]:
            if idn not in std or nn not in std:
                continue
            ids = _str(std[idn][0][:])
            names = _str(std[nn][0][:])
            idc, nc = codes(std[idn]), codes(std[nn])
            tt = {}
            if kind == "tissue" and "tissue_type" in std:
                ttn = _str(std["tissue_type"][0][:])
                ttc = codes(std["tissue_type"])
            else:
                ttn = ttc = None
            tmap = term_names(idc, nc, ids, names)
            cnt = np.bincount(idc[idc >= 0], minlength=len(ids))
            first = {}
            if ttc is not None:
                u, fi = np.unique(idc[idc >= 0], return_index=True)
                pos = np.flatnonzero(idc >= 0)[fi]
                first = {ids[k]: (ttn[ttc[p]] if ttc[p] >= 0 else "") for k, p in zip(u, pos)}
            out[kind] = (ids, idc, tmap)
            for k in np.flatnonzero(cnt):
                t = ids[k]
                rows.append([ds["dataset_id"], ds["collection_id"], org, nn, "curated_" + kind, tmap[t],
                             int(cnt[k]), t, tmap[t], 1.0, "", 0.0, first.get(t, "")])
        curated_ct = set(r[5] for r in rows if r[4] == "curated_cell_type")
        kept = 0
        for c, rc in cand:
            cats = _str(rc[0][:])
            if all(re.fullmatch(r"[\d.\-]+", x) for x in cats) or set(cats) == curated_ct:
                continue
            cc = codes(rc)
            ok = cc >= 0
            for kind, thr, mint in [("cell_type", 0.6, 2), ("tissue", 0.8, 2)]:
                if kind not in out:
                    continue
                ids, idc, tmap = out[kind]
                m = ok & (idc >= 0)
                if not m.any():
                    continue
                tab = np.bincount(cc[m] * len(ids) + idc[m], minlength=len(cats) * len(ids)).reshape(len(cats), len(ids))
                tot = tab.sum(1)
                srt = np.argsort(-tab, axis=1)
                maj = srt[:, 0]
                majn = tab[np.arange(len(cats)), maj]
                purity = majn.sum() / tot.sum()
                if purity < thr or len(set(maj[tot > 0])) < mint:
                    continue
                if kind == "cell_type" or True:
                    kept += 1
                    for i in np.flatnonzero(tot):
                        s = srt[i, 1] if len(ids) > 1 else None
                        sn = tab[i, s] if s is not None else 0
                        rows.append([ds["dataset_id"], ds["collection_id"], org, c, kind, cats[i], int(tot[i]),
                                     ids[maj[i]], tmap[ids[maj[i]]], round(majn[i] / tot[i], 4),
                                     ids[s] if sn > 0 else "", round(sn / tot[i], 4) if sn > 0 else 0.0, ""])
                    break  # cell-type column wins over tissue
    return rows, kept, "ok"


def work(ds):
    last = None
    for attempt in range(2):
        try:
            rows, kept, st = process(ds)
            return ds["dataset_id"], rows, kept, st, ""
        except Skip as e:
            return ds["dataset_id"], [], 0, str(e).split(":")[0], str(e)
        except Exception as e:  # retry once
            last = "%s: %s" % (type(e).__name__, str(e)[:300])
    return ds["dataset_id"], [], 0, "failed", last


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    import os
    os.makedirs(a.out, exist_ok=True)
    with urllib.request.urlopen(API, timeout=120) as r:
        dss = json.load(r)
    dss = [d for d in dss if any(x["filetype"] == "H5AD" for x in d.get("assets", []))]
    dss.sort(key=lambda d: (d["collection_id"], d["dataset_id"]))
    if a.limit:
        dss = dss[:a.limit]
    print("datasets:", len(dss), flush=True)
    meta = {d["dataset_id"]: d for d in dss}
    t0 = time.time()
    res = {}
    # smallest obs first is not needed; submit in order
    with ProcessPoolExecutor(a.workers) as ex:
        futs = [ex.submit(work, d) for d in dss]
        for i, fu in enumerate(as_completed(futs), 1):
            did, rows, kept, st, err = fu.result()
            res[did] = (rows, kept, st, err)
            if i % 50 == 0 or i == len(dss):
                el = time.time() - t0
                print("%d/%d done, %.0f s elapsed, projected total %.0f s" % (i, len(dss), el, el / i * len(dss)),
                      flush=True)
    nrow = 0
    with gzip.open(a.out + "/labels.csv.gz", "wt", newline="") as g, \
            open(a.out + "/datasets.csv", "w", newline="") as dsf, \
            open(a.out + "/failures.csv", "w", newline="") as ff:
        w = csv.writer(g)
        w.writerow(FIELDS)
        wd = csv.writer(dsf)
        wd.writerow(["dataset_id", "collection_id", "title", "organism", "cell_count", "n_author_columns_kept", "status"])
        wf = csv.writer(ff)
        wf.writerow(["dataset_id", "status", "error"])
        for d in dss:
            rows, kept, st, err = res[d["dataset_id"]]
            w.writerows(rows)
            nrow += len(rows)
            wd.writerow([d["dataset_id"], d["collection_id"], d["title"],
                         d["organism"][0]["label"] if d.get("organism") else "", d["cell_count"], kept, st])
            if st != "ok":
                wf.writerow([d["dataset_id"], st, err])
    print("rows:", nrow, "total seconds: %.0f" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    sys.exit(main())
