"""A532 sanity: spliced counts (shards) vs recount3's own gene_sums for the same samples (non-clock genes only).
Spearman over genes per sample, ratio of medians, and the values of housekeeping genes. Usage: sanity_gene_sums.py <ccle|gtex> sample..."""
import gzip
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
OUT = D / "recount3_a532"
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP RORA TEF CIART".split()
HK = "ACTB GAPDH B2M PPIA RPL13A TBP HPRT1 UBC EEF1A1 TUBB RPLP0 PGK1".split()
src, samples = sys.argv[1], sys.argv[2:]
gs = D / "tmp/a532/gs" / ("sra.gene_sums.SRP186687.G029.gz" if src == "ccle" else "gtex.gene_sums.SKIN.G029.gz")
with gzip.open(gs, "rt") as f:
    f.readline()
    hdr = f.readline().rstrip("\n").split("\t") if False else None
ref = pd.read_csv(gs, sep="\t", comment="#", index_col=0, usecols=lambda c: c in ["gene_id", *samples])
rd = pd.read_csv(D / "tmp/a532/gs" / ("sra.recount_qc.SRP186687.MD.gz" if src == "ccle" else "../../../recount3_a532/metadata/gtex.recount_qc.SKIN.MD.gz"), sep="\t").set_index("external_id")["star.average_mapped_length"]
gr = pd.read_csv(OUT / "regions/gene_regions.csv").set_index("gene_id")
nm = gr.gene_name
for s in samples:
    mine = pd.Series(np.load(OUT / "shards" / f"{s}.npz")["spl"], index=gr.index)
    theirs = ref[s] / rd[s]
    common = mine.index.intersection(theirs.index)
    keep = [g for g in common if nm[g] not in CLOCK]
    a, b = mine[keep], theirs[keep]
    ok = (a > 0) | (b > 0)
    hk = [g for g in keep if nm[g] in HK]
    print(s, f"genes {ok.sum()}  Spearman {spearmanr(a[ok], b[ok])[0]:.4f}  median ratio mine/recount3 (genes >100 reads) {np.median((a / b)[b > 100]):.3f}")
    print("   HK rank agreement (Spearman over", len(hk), "housekeeping genes):", f"{spearmanr(a[hk], b[hk])[0]:.3f}", {nm[g]: (round(a[g]), round(b[g])) for g in hk[:6]})
