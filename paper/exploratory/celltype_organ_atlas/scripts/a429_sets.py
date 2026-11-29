"""A429 step 2b: 100 expression-matched companion sets of 14 genes per organ (A263 rule), from the genome-wide
subsample of `a429_subsample.py`. No clock statistic.

Matching variable (A263): log of the mean fraction over rows (rows = donor x dataset x fine type sums of the subsample
with >= 20 cells), genes with mean row count >= 1; clock-like genes excluded from the pools (`pseudo_clock_genes`).
Seed `[429, organ index]`.

    python a429_sets.py
Output (`../output/a429_sets.csv`): organ, set, genes (';'); `../output/a429_matching.csv`: per organ rows, cells, genes kept.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import clocksync as cs
from clocksync.paired import pseudo_waveforms

OUT = Path(__file__).resolve().parents[1] / "output"
DEST = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "cells" / "a429_celltype_map"
ORGANS = ["lung", "kidney", "liver", "heart", "colon"]
N_SETS, MIN_ROW_CELLS = 100, 20
ALIAS = {"BMAL1": "ARNTL", "CHRONO": "CIART", "C1ORF51": "CIART"}


def main():
    wf = cs.gtex()
    var = pd.read_csv(DEST / "genes_census.csv").drop_duplicates("sym")
    sets, info = [], []
    for oi, o in enumerate(ORGANS):
        S = sp.load_npz(DEST / f"subsample_{o}.npz").tocsc()
        rows = pd.read_csv(DEST / f"subsample_{o}_rows.csv")
        keep = (rows.n_cells >= MIN_ROW_CELLS).to_numpy()
        S = S[np.flatnonzero(keep)][:, var.soma_joinid.to_numpy()].tocsr()
        depth = rows.depth.to_numpy()[keep]
        mean_count = np.asarray(S.mean(0)).ravel()
        frac = np.asarray(sp.diags(1 / depth).dot(S).mean(0)).ravel()
        lm_all = pd.Series(np.log(frac + 1e-12), index=var.sym.to_numpy())
        lm = lm_all[(mean_count >= 1) | lm_all.index.isin(wf.genes)]  # clock genes stay (their bins are the targets)
        missing = [g for g in wf.genes if g not in lm.index]
        if missing:
            raise SystemExit(f"{o}: clock genes absent from the Census var table: {missing}")
        for j, w in enumerate(pseudo_waveforms(lm, N_SETS, np.random.default_rng([429, oi]), wf, "matched")):
            sets.append(dict(organ=o, set=j, genes=";".join(w.genes)))
        info.append(dict(organ=o, rows=int(keep.sum()), cells=int(rows.n_cells[keep].sum()), genes_kept=len(lm)))
    pd.DataFrame(sets).to_csv(OUT / "a429_sets.csv", index=False)
    pd.DataFrame(info).to_csv(OUT / "a429_matching.csv", index=False)
    print(pd.DataFrame(info))


if __name__ == "__main__":
    main()
