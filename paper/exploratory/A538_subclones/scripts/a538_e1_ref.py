"""A538 E1, step 0 (no clock statistic): the patient's reference-cell score quantiles (q95 as in subclones.py, plus q99) for the 141+ patients
of the A538 pseudobulk sets. Reference profile exactly as `subclones.py` (own reference cells, same gene exclusions and baseline).
    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A538_subclones/scripts/a538_e1_ref.py
-> output/e1/reference_q.csv"""
from __future__ import annotations

import multiprocessing as mp
import time
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import subclones as SC
from clocksync.config import limit_threads
from common.datasets.cancer_common import cnv

OUT = SC.OUT / "e1"


def task(source, patients):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    try:
        pats, names, stored = SC.read_patients(source, patients)
        cols, chrom, _ = SC.gene_axis(names, cnv.positions())
        rows = []
        for p, d in pats.items():
            n = d["X"].shape[0]
            R, Ru = d["R"], d["Rumi"]
            if n < 2 * SC.MIN_SUB or R.shape[0] < SC.MIN_REF:
                continue
            base = cnv.log_norm(R, Ru, cols).mean(0)
            expressed = np.asarray(d["X"][:, cols].sum(0)).ravel() / n >= 0.1
            _, rs = SC.profiles_chunked(R, Ru, cols, base, chrom, expressed)
            rows.append(dict(donor=f"{source}|{p}", ref_q95=float(np.quantile(rs, .95)), ref_q99=float(np.quantile(rs, .99)), n_ref=R.shape[0]))
        return pd.DataFrame(rows), ""
    except Exception:  # noqa: BLE001
        import traceback
        return None, traceback.format_exc()[-500:]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    P = pd.read_csv(SC.OUT / "pseudobulks/patients.csv")
    keep = set(P.donor)
    T = pd.read_csv(SC.SET387)
    todo = []
    for s, g in T.groupby("source"):
        ids = g.id.astype(str).tolist()
        for k in range(0, len(ids), SC.CHUNK):
            sel = [i for i in ids[k:k + SC.CHUNK] if f"{s}|{i}" in keep]
            if sel:
                todo.append((s, sel))
    SC.log(f"{len(todo)} chunks")
    (OUT / "ref_parts").mkdir(exist_ok=True)
    tabs = []
    for k, (s, p) in enumerate(todo):  # resumable, sequential (memory)
        f = OUT / "ref_parts" / f"{s}_{k}.csv"
        if f.exists():
            tabs.append(pd.read_csv(f)); continue
        parts = []
        for i in p:  # one patient per task for the chunks not done (memory of the large cohorts)
            with mp.get_context("spawn").Pool(1, maxtasksperchild=1) as pool:  # fresh process per patient: memory is returned
                R, e = pool.apply(task, (s, [i]))
            if R is None:
                SC.log("FAILED", s, i, e)
            else:
                parts.append(R)
        if parts:
            R = pd.concat(parts); R.to_csv(f, index=False); tabs.append(R); SC.log(f"{k + 1}/{len(todo)}")
    pd.concat(tabs).to_csv(OUT / "reference_q.csv", index=False)
    SC.log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
