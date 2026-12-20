"""A538 power-note data (NO clock statistic): per qualifying patient (152; `robust` = primary 46) four genome-wide malignant-cell pseudobulks.

Cell numbers are matched by construction: n_s = min(size subclone 1, size subclone 2), made even; S1 / S2 = n_s random cells of
subclone 1 / 2 (the subclone pair). The random-half pair re-partitions the SAME 2 n_s cells within subclone: H1 = a random half of S1 plus a
random half of S2, H2 = the rest, so every pseudobulk (S1, S2, H1, H2) has exactly n_s cells and both halves carry the tumour's
(equalised) subclone mix. Seed [538, crc32(donor)].

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A538_subclones/scripts/build_pseudobulks.py --jobs 2
-> output/pseudobulks/pb_<source>_c<k>.parquet (donor, pb, stratum, n_cells, depth, median_umi, genes), output/pseudobulks/patients.csv
"""
from __future__ import annotations

import argparse
import time
import warnings
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import subclones as SC
from clocksync.config import limit_threads

OUT = SC.OUT
PB = OUT / "pseudobulks"
log = SC.log


def pseudobulks(X, umi, lab, donor):
    rng = np.random.default_rng([538, zlib.crc32(donor.encode())])
    i1, i2 = np.flatnonzero(lab == 1), np.flatnonzero(lab == 2)
    n = min(len(i1), len(i2))
    n -= n % 2
    s1, s2 = rng.choice(i1, n, replace=False), rng.choice(i2, n, replace=False)
    a1, a2 = rng.permutation(s1), rng.permutation(s2)
    groups = {"S1": s1, "S2": s2, "H1": np.concatenate([a1[:n // 2], a2[:n // 2]]), "H2": np.concatenate([a1[n // 2:], a2[n // 2:]])}
    return {k: (np.asarray(X[v].sum(0)).ravel().astype(np.float32), len(v), float(umi[v].sum()), float(np.median(umi[v])))
            for k, v in groups.items()}, n


def task(source, patients, tag, labels, strata):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f = PB / f"pb_{source}{tag}.parquet"
    if f.exists():
        return source, tag, pd.read_parquet(f, columns=["donor", "pb", "n_cells"]), ""
    try:
        pats, names, _ = SC.read_patients(source, patients)
        rows, mats = [], []
        for p, d in pats.items():
            donor = f"{source}|{p}"
            lab = labels[donor]
            assert len(lab) == d["X"].shape[0], donor
            out, n = pseudobulks(d["X"], d["umi"], lab, donor)
            for k, (v, nc, dep, mu) in out.items():
                rows.append(dict(donor=donor, pb=k, stratum=strata[donor], n_cells=nc, depth=dep, median_umi=mu))
                mats.append(v)
        G = pd.concat([pd.DataFrame(rows), pd.DataFrame(np.vstack(mats), columns=names)], axis=1)
        G.to_parquet(f)
        return source, tag, G[["donor", "pb", "n_cells"]], ""
    except Exception:  # noqa: BLE001
        import traceback
        return source, tag, None, traceback.format_exc()[-500:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    PB.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    P = pd.read_csv(OUT / "feasibility/patients.csv")
    T = pd.read_csv(SC.SET387).set_index("donor")
    q = P[P.qualifies.fillna(False)]
    strata = T.strata.to_dict()
    lab = {}
    for f in (OUT / "subclones").glob("*.csv.gz"):
        c = pd.read_csv(f, usecols=["donor", "cell_idx", "subclone"])
        for d, g in c[c.donor.isin(set(q.donor))].groupby("donor"):
            lab[d] = g.sort_values("cell_idx").subclone.to_numpy()
    todo = []
    for s, g in T.reset_index().groupby("source"):  # same chunking as subclones.py (reading order unaffected)
        ids = g.id.astype(str).tolist()
        for k in range(0, len(ids), SC.CHUNK):
            keep = [i for i in ids[k:k + SC.CHUNK] if f"{s}|{i}" in set(q.donor)]
            if keep:
                todo.append((s, keep, f"_c{k // SC.CHUNK}"))
    log(f"{len(q)} patients, {len(todo)} chunks")
    tabs = []
    for s, t, G, e in Parallel(n_jobs=a.jobs, return_as="generator")(delayed(task)(s, p, t, lab, strata) for s, p, t in todo):
        if G is None:
            log(f"{s}{t}: FAILED {e}")
        else:
            tabs.append(G); log(f"{s}{t}: ok")
    A = pd.concat(tabs)
    N = A[A.pb == "S1"].set_index("donor").n_cells.rename("n_per_pseudobulk")
    out = q[["donor", "cancer", "source", "robust"]].merge(N, left_on="donor", right_index=True, how="left")
    out.to_csv(PB / "patients.csv", index=False)
    log(f"done {(time.time() - t0) / 60:.1f} min; cells per pseudobulk median {out.n_per_pseudobulk.median()}")


if __name__ == "__main__":
    main()
