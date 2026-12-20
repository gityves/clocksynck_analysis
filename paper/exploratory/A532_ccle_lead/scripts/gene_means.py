"""A532 blind-safe summary: per-gene MEAN spliced and unspliced counts (across samples) of the 14 clock genes, per source.
No statistic relating samples to each other. Reads the shards (works before `assemble`). Writes output/inventory/clock_gene_means.csv."""
import os
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
OUT = D / "recount3_a532"
INV = Path(__file__).resolve().parents[1] / "output" / "inventory"
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP RORA TEF CIART".split()
gr = pd.read_csv(OUT / "regions/gene_regions.csv")
jobs = pd.read_csv(INV / "jobs.csv")
rows = []
for src, j in jobs.groupby("source"):
    ids = [s for s in j["sample"] if (OUT / "shards" / f"{s}.npz").exists()]
    z = [np.load(OUT / "shards" / f"{s}.npz") for s in ids]
    spl = np.mean([x["spl"] for x in z], 0)
    uns = np.mean([x["unspl"] for x in z], 0)
    for g in CLOCK:
        i = int(np.flatnonzero(gr.gene_name.values == g)[0])
        rows.append((src, len(ids), g, gr.n_unspl_bases[i], spl[i], uns[i]))
r = pd.DataFrame(rows, columns=["source", "n_samples", "gene", "direct_intron_bp", "mean_spliced", "mean_unspliced"]).round(2)
r.to_csv(INV / "clock_gene_means.csv", index=False)
print(r.to_string(index=False))
