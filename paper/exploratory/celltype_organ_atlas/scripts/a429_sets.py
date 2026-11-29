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
import a429_common as C
from clocksync._core.controls import IMMEDIATE_EARLY, GC_TARGETS, pseudo_clock_genes

OUT, DEST, ORGANS = C.OUT, C.DEST, C.ORGANS
SEED = int(C.BATCH[1:])  # 429 / 442
N_SETS, MIN_ROW_CELLS = 100, 20
ALIAS = {"BMAL1": "ARNTL", "CHRONO": "CIART", "C1ORF51": "CIART"}


def main():
    wf = cs.gtex()
    var = pd.read_csv(DEST / "genes_census.csv").drop_duplicates("sym")
    sets, info, nr = [], [], []
    for oi, o in enumerate(ORGANS):
        S = sp.load_npz(DEST / f"subsample_{o}.npz").tocsc()
        rows = pd.read_csv(DEST / f"subsample_{o}_rows.csv")
        keep = (rows.n_cells >= MIN_ROW_CELLS).to_numpy()
        S = S[np.flatnonzero(keep)][:, var.soma_joinid.to_numpy()].tocsr()
        depth = rows.depth.to_numpy()[keep]
        mean_count = np.asarray(S.mean(0)).ravel()
        frac = np.asarray(sp.diags(1 / depth).dot(S).mean(0)).ravel()
        lm_all = pd.Series(np.log(frac + 1e-12), index=var.sym.to_numpy())
        lm = lm_all[(mean_count >= 1) | lm_all.index.isin(list(wf.genes) + ["NR3C1"])]  # clock genes stay (their bins are the targets)
        missing = [g for g in wf.genes if g not in lm.index]
        if missing:
            raise SystemExit(f"{o}: clock genes absent from the Census var table: {missing}")
        for j, w in enumerate(pseudo_waveforms(lm, N_SETS, np.random.default_rng([SEED, oi]), wf, "matched")):
            sets.append(dict(organ=o, set=j, genes=";".join(w.genes)))
        if C.BATCH != "a429":  # A442: level-matched single-gene companions of NR3C1 (deciles; GC targets / IEGs excluded)
            lr = lm[~lm.index.isin(IMMEDIATE_EARLY) & ~lm.index.isin(GC_TARGETS)]
            if "NR3C1" not in lr.index:
                raise SystemExit(f"{o}: NR3C1 below the expression floor")
            for j, g in enumerate(pseudo_clock_genes(lr, N_SETS, np.random.default_rng([SEED, 10 + oi]), genes=["NR3C1"], n_bins=10)):
                nr.append(dict(organ=o, set=j, gene=g[0]))
        info.append(dict(organ=o, rows=int(keep.sum()), cells=int(rows.n_cells[keep].sum()), genes_kept=len(lm)))
    pd.DataFrame(sets).to_csv(C.SETS, index=False)
    pd.DataFrame(info).to_csv(OUT / f"{C.BATCH}_matching.csv", index=False)
    if nr:
        pd.DataFrame(nr).to_csv(OUT / f"{C.BATCH}_nr3c1_sets.csv", index=False)
    print(pd.DataFrame(info))


if __name__ == "__main__":
    main()
