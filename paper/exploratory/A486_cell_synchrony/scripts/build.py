"""A486 data build (BLIND: no clock statistic): random half-splits of the cells of each tumour pseudobulk.

For every A401 / A441 patient whose source has cell-level counts on disk (the A423 loaders: A388 cohorts and GEO builds;
Census, Wu / Pal and Bassez sources are pseudobulk-only and do not enter), each cell of the tumour samples is assigned to
half A or B by a fair coin (seed [486, crc32(donor), unit]), separately per unit:
  cancer       tumour epithelial cells (marker rule); where stored copy-number calls exist (`a423.stored_calls`), only the
               cells called malignant (the A388 class-C definition)
  fibroblast, endothelial, myeloid   marker-rule tumour compartments (references)
Per patient x unit x half: genome-wide summed counts (canonical symbols), cells, depth, median UMI.
A unit enters a later stage only with >= 50 cells in each half (checked there, not here).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A486_cell_synchrony/scripts/build.py --jobs 2
-> output/cache/half_<source>.parquet, output/build/{patients,errors}.csv
"""
from __future__ import annotations

import argparse
import gc
import sys
import time
import warnings
import zlib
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

OUT = HERE.parents[1] / "output"
CACHE = OUT / "cache"
SEED = 486
UNITS = ("cancer", "fibroblast", "endothelial", "myeloid")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def coin(donor: str, unit: str, n: int) -> np.ndarray:
    """Half labels (True = A) of n cells, in reading order."""
    return np.random.default_rng([SEED, zlib.crc32(donor.encode()), UNITS.index(unit)]).random(n) < 0.5


def build_source(source, patients, cancer_of, stratum_of):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f, ft = CACHE / f"half_{source}.parquet", CACHE / f"half_{source}_patients.csv"
    if f.exists() and ft.exists():
        return source, pd.read_csv(ft), ""
    try:
        samples = (S.geo_samples(source, set(patients)) if source in U.GEO_CANCER
                   else S.a388_samples(source, set(patients)))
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

        acc = {}  # (patient, unit) -> dict(cells: list of (csr rows mapped), umi list)
        for sample, patient, load in samples:
            X, _g, umi, comp, bcs, sym = load()
            X = sp.csr_matrix(X)
            gi = gene_ids(sym)
            P = sp.csr_matrix((np.ones(len(gi)), (np.arange(len(gi)), gi)), shape=(len(gi), len(names)))
            umi = np.asarray(umi, float)
            sel = {u: comp == u for u in UNITS if u != "cancer"}
            epi = comp == "epithelial"
            if calls is not None:
                m = calls.reindex(pd.MultiIndex.from_arrays([np.full(len(bcs), sample), np.asarray(bcs).astype(str)]))
                epi = epi & (m.cnv_call.to_numpy(object) == "malignant")
            sel["cancer"] = epi
            for u, mask in sel.items():
                i = np.flatnonzero(mask)
                if not len(i):
                    continue
                d = acc.setdefault((patient, u), dict(X=[], umi=[]))
                d["X"].append((X[i] @ P).tocsr().astype(np.float32))
                d["umi"].append(umi[i])
            del X
            gc.collect()
        n = len(names)
        rows, pats = [], []
        for (p, u), d in acc.items():
            for k in range(len(d["X"])):
                d["X"][k].resize((d["X"][k].shape[0], n))
            Xp, umi = sp.vstack(d["X"]).tocsr(), np.concatenate(d["umi"])
            donor = f"{source}|{p}"
            a = coin(donor, u, Xp.shape[0])
            r = dict(source=source, patient=p, donor=donor, cancer=cancer_of.get(donor), unit=u, n_cells=Xp.shape[0],
                     n_A=int(a.sum()), n_B=int((~a).sum()), cancer_def="cnv_malignant" if (u == "cancer" and calls is not None)
                     else ("marker_epithelial" if u == "cancer" else "marker"))
            pats.append(r)
            for h, m in (("A", a), ("B", ~a)):
                i = np.flatnonzero(m)
                if not len(i):
                    continue
                rows.append((dict(donor=donor, unit=u, half=h, stratum=stratum_of.get(donor), n_cells=len(i),
                                  depth=float(umi[i].sum()), median_umi=float(np.median(umi[i]))),
                             np.asarray(Xp[i].sum(0)).ravel().astype(np.float32)))
        T = pd.DataFrame(pats)
        if rows:
            G = pd.concat([pd.DataFrame([m for m, _ in rows]),
                           pd.DataFrame(np.vstack([v for _, v in rows]), columns=names)], axis=1)
            G = G.T.groupby(level=0, sort=False).first().T if G.columns.duplicated().any() else G
            G.to_parquet(f)
        T.to_csv(ft, index=False)
        return source, T, ""
    except Exception as e:  # noqa: BLE001
        return source, None, f"{type(e).__name__}: {e}"[:300]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    (OUT / "build").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    _frames, _donors, f388, stratum_of = pd.read_pickle(A401 / "output/a423/cache/pool_slim.pkl")
    del _frames
    donors = pd.read_csv(A401 / "output/a441/cache/donors.csv")  # the A441 patients (deduplicated, with a cancer)
    cancer_of = dict(zip(donors.donor, donors.cancer))
    srcs = [s for s in sorted(set(donors.source)) if (s in f388 or s in U.GEO_CANCER) and s not in S.NOT_SPLIT]
    if args.only:
        srcs = [s for s in srcs if s in args.only]
    log(f"{len(srcs)} sources:", ", ".join(srcs))
    todo = [(s, [d.split("|", 1)[1] for d in donors[donors.source == s].donor]) for s in srcs]
    res = Parallel(n_jobs=args.jobs, return_as="generator")(
        delayed(build_source)(s, p, cancer_of, stratum_of) for s, p in todo)
    tabs, errs = [], []
    for s, T, e in res:
        if T is None:
            errs.append(dict(source=s, error=e))
            log(f"{s}: FAILED {e}")
        else:
            tabs.append(T)
            log(f"{s}: {T.donor.nunique() if len(T) else 0} patients")
    pd.DataFrame(errs, columns=["source", "error"]).to_csv(OUT / "build/errors.csv", index=False)
    P = pd.concat(tabs, ignore_index=True)
    P.to_csv(OUT / "build/patients.csv", index=False)
    ok = P[(P.n_A >= 50) & (P.n_B >= 50)]
    log("patients with >= 50 cells per half\n" + ok.groupby(["unit"]).donor.nunique().to_string())
    log(f"build done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
