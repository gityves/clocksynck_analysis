"""A437 data step: the glucocorticoid panel read for the A429 cells, and its 100 companion sets per organ. No expression
of the panel is read here.

GC = FKBP5, TSC22D3, ZBTB16, KLF9 (A433 set without DUSP1); NR3C1. Companions: one gene per GC gene from the same expression
decile (log mean fraction over rows of the A429 genome-wide subsample, as `a429_sets.py`), clock-like and immediate-early
genes excluded (`clocksync` CLOCK_LIKE, IMMEDIATE_EARLY); seed [437, organ index].

    python a437_sets.py
Output (`../output/`): a437_sets.csv (organ, set, genes ';'), a437_panel.csv (the gene panel read by
`a429_census.py --panel a437`).
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from clocksync._core.controls import IMMEDIATE_EARLY, pseudo_clock_genes

OUT = Path(__file__).resolve().parents[1] / "output"
DEST = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "cells" / "a429_celltype_map"
ORGANS = ["lung", "kidney", "liver", "heart", "colon"]
GC = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9"]
EXTRA = ["NR3C1"]
N_SETS, MIN_ROW_CELLS = 100, 20


def main():
    var = pd.read_csv(DEST / "genes_census.csv").drop_duplicates("sym")
    sets = []
    for oi, o in enumerate(ORGANS):
        S = sp.load_npz(DEST / f"subsample_{o}.npz").tocsc()
        rows = pd.read_csv(DEST / f"subsample_{o}_rows.csv")
        keep = (rows.n_cells >= MIN_ROW_CELLS).to_numpy()
        S = S[np.flatnonzero(keep)][:, var.soma_joinid.to_numpy()].tocsr()
        depth = rows.depth.to_numpy()[keep]
        mean_count = np.asarray(S.mean(0)).ravel()
        frac = np.asarray(sp.diags(1 / depth).dot(S).mean(0)).ravel()
        lm = pd.Series(np.log(frac + 1e-12), index=var.sym.to_numpy())
        lm = lm[((mean_count >= 1) | lm.index.isin(GC)) & ~lm.index.isin(IMMEDIATE_EARLY)]
        missing = [g for g in GC + EXTRA if g not in var.sym.values]
        if missing:
            raise SystemExit(f"{o}: panel genes absent from the Census var table: {missing}")
        # pseudo_clock_genes drops CLOCK_LIKE (GC targets included) from the pool and bins the remaining genes; the GC
        # genes' own bins are found from their log mean, so they are added back for binning only
        for j, g in enumerate(pseudo_clock_genes(lm, N_SETS, np.random.default_rng([437, oi]), genes=GC, n_bins=10)):
            sets.append(dict(organ=o, set=j, genes=";".join(g)))
    sets = pd.DataFrame(sets)
    sets.to_csv(OUT / "a437_sets.csv", index=False)
    panel = list(dict.fromkeys(GC + EXTRA + [x for s in sets.genes for x in s.split(";")]))
    pd.Series(panel, name="gene").to_csv(OUT / "a437_panel.csv", index=False)
    print(f"sets {len(sets)}, panel genes {len(panel)}")


if __name__ == "__main__":
    main()
