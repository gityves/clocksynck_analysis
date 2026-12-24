"""Rhythmic output genes of each GTEx tissue on the donors' internal phase (rule of A373: all ages, every donor with a CHIRAL phase,
genes with median CPM >= 5 outside the clock-like and responsive lists, BH q <= 0.05, 100 clearest). Aggregates only.

    python tissue_programmes.py       # ../output/tissue_programmes.csv (tissue, gene, amp, hour)
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[3]), str(HERE.parents[3] / "results/figure_3/scripts/gtex_cues")]
import numpy as np
import pandas as pd
from clocksync.config import limit_threads
from common import clock_outputs as C, gtex
from compute_dip_arm import read_dip

limit_threads(8)
OUT = HERE.parents[1] / "output"
OUT.mkdir(parents=True, exist_ok=True)
dip, rows = read_dip(), []
pb, don = gtex.load(hardy=(0, 1, 2), genes="all", require_tod=False, min_donors=60)
cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
genes = list(cols[~cols.duplicated(keep=False)])
for t, r in pb.groupby("compartment"):
    r = r[r.donor.isin(dip.index)]
    if len(r) < 60:
        continue
    X = C.Expression.from_counts(r.set_index("donor")[genes], r.depth.to_numpy(float), min_cpm=5)
    w = C.rhythmic_programme(X, dip.loc[X.y.index].to_numpy(float))
    print(t, len(r), None if w is None else len(w.genes), flush=True)
    if w is not None:
        rows.append(pd.DataFrame(dict(tissue=t, gene=w.genes, amp=w.amp, hour=np.asarray(w.psi) / C.W24)))
pd.concat(rows).to_csv(OUT / "tissue_programmes.csv", index=False)
