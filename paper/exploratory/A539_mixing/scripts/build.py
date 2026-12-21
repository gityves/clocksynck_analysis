"""A539 stage 1 data build (BLIND: counts and cell numbers only, no clock statistic).

For every patient of the A486 cancer-cell set (387; `A537/output/inventory/set387_patients.csv`) the cells of the tumour samples are summed, genome-wide
(canonical symbols), into
  cancer     tumour epithelial cells, the A486 definition (cells called malignant where copy-number calls are stored)         K
  fibroblast, endothelial, mural   marker-rule tumour compartments (stromal-vascular S = their sum)                          S
  all        every cell of the patient's tumour sample(s)                                                                   W (bulk analogue)
  <label>    cell counts per marker compartment (all labels), for the purity w_p
Per patient x unit: summed counts, n_cells, depth (sum of counts), median UMI. The A423 `epi_high` pseudobulks (purified cancer cells) are copied from the
A423 split cache by `inventory.py`.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A539_mixing/scripts/build.py --jobs 2
-> output/pseudobulks/pb_<source>.parquet, pb_<source>_cells.csv
"""
from __future__ import annotations

import argparse
import gc
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
A401 = PAPER / "exploratory/A401_cancer_timekeeping"
sys.path.insert(0, str(A401 / "scripts"))
sys.path.insert(0, str(A401 / "build_geo"))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a401 as U  # noqa: E402
import a423 as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

OUT = HERE.parents[1] / "output/pseudobulks"
SET387 = PAPER / "exploratory/A537_shared_state/output/inventory/set387_patients.csv"
UNITS = ("cancer", "fibroblast", "endothelial", "mural", "all")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def build_source(source, patients):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f, fc = OUT / f"pb_{source}.parquet", OUT / f"pb_{source}_cells.csv"
    if f.exists() and fc.exists():
        return source, len(patients), ""
    try:
        samples = (S.geo_samples(source, set(patients)) if source in U.GEO_CANCER else S.a388_samples(source, set(patients)))
        calls = S.stored_calls(source)
        ids, names = {}, []

        def gene_ids(sym):
            out = []
            for s in sym:
                c = canonical(str(s))
                if c not in ids:
                    ids[c] = len(names)
                    names.append(c)
                out.append(ids[c])
            return np.array(out)

        acc, labs = {}, {}
        for sample, patient, load in samples:
            X, _g, umi, comp, bcs, sym = load()
            X = sp.csr_matrix(X)
            gi = gene_ids(sym)
            P = sp.csr_matrix((np.ones(len(gi)), (np.arange(len(gi)), gi)), shape=(len(gi), len(names)))
            umi = np.asarray(umi, float)
            comp = np.asarray(comp).astype(str)
            epi = comp == "epithelial"
            if calls is not None:
                m = calls.reindex(pd.MultiIndex.from_arrays([np.full(len(bcs), sample), np.asarray(bcs).astype(str)]))
                epi = epi & (m.cnv_call.to_numpy(object) == "malignant")
            sel = {"cancer": epi, "fibroblast": comp == "fibroblast", "endothelial": comp == "endothelial",
                   "mural": comp == "mural", "all": np.ones(len(comp), bool)}
            for u, mask in sel.items():
                i = np.flatnonzero(mask)
                if not len(i):
                    continue
                d = acc.setdefault((patient, u), dict(X=[], umi=[]))
                d["X"].append((sp.csr_matrix(X[i].sum(0)) @ P).tocsr().astype(np.float64))
                d["umi"].append(umi[i])
            lab = labs.setdefault(patient, {})
            for c, n in zip(*np.unique(comp, return_counts=True)):
                lab[c] = lab.get(c, 0) + int(n)
            del X
            gc.collect()
        n = len(names)
        rows, vec = [], []
        for (p, u), d in acc.items():
            tot = np.zeros(n)
            for x in d["X"]:
                tot[:x.shape[1]] += np.asarray(x.todense()).ravel()
            umi = np.concatenate(d["umi"])
            rows.append(dict(donor=f"{source}|{p}", unit=u, n_cells=len(umi), depth=float(umi.sum()), median_umi=float(np.median(umi))))
            vec.append(tot.astype(np.float32))
        G = pd.concat([pd.DataFrame(rows), pd.DataFrame(np.vstack(vec), columns=names)], axis=1)
        if G.columns.duplicated().any():
            G = G.T.groupby(level=0, sort=False).first().T
        G.to_parquet(f)
        pd.DataFrame([dict(donor=f"{source}|{p}", label=c, n_cells=k) for p, v in labs.items() for c, k in v.items()]).to_csv(fc, index=False)
        return source, len(labs), ""
    except Exception as e:  # noqa: BLE001
        return source, None, f"{type(e).__name__}: {e}"[:300]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    S387 = pd.read_csv(SET387)
    srcs = sorted(S387.source.unique())
    if args.only:
        srcs = [s for s in srcs if s in args.only]
    # largest first: the big cohorts (GSE178341, ...) start while the lane is free
    todo = [(s, [d.split("|", 1)[1] for d in S387[S387.source == s].donor]) for s in srcs]
    todo.sort(key=lambda t: -len(t[1]))
    log(f"{len(todo)} sources, {len(S387)} patients")
    errs = []
    for s, n, e in Parallel(n_jobs=args.jobs, return_as="generator")(delayed(build_source)(s, p) for s, p in todo):
        log(f"{s}: {'FAILED ' + e if n is None else str(n) + ' patients'}")
        if n is None:
            errs.append(dict(source=s, error=e))
    pd.DataFrame(errs, columns=["source", "error"]).to_csv(OUT / "errors.csv", index=False)
    log(f"build done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
