"""A626: GC content, mRNA length and gene length of every protein-coding gene (GENCODE 46, longest transcript), the main ways a library can disturb single-cell counts.

    python -I sequence.py        # $SCCC_DATA/reference/gencode46_transcripts/genes.tsv: gene, gc (whole mRNA), gc_end (last 500 nt), length (nt), span (bp of the gene)

    design(genes, level)         genes x columns (1, level, length, span: linear and square; both GC; no sequence known), for the companion "own hours"
"""
import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd

REF = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "reference"
OUT = REF / "gencode46_transcripts/genes.tsv"
_T = None


def design(genes, level):
    global _T
    if _T is None:
        _T = pd.read_csv(OUT, sep="\t").set_index("gene")
    t = _T.reindex(genes)
    none = t.gc.isna().to_numpy(float)
    x = np.c_[np.asarray(level, float), np.log(t.length), np.log(t.span), t.gc, t.gc_end]
    x = np.where(np.isfinite(x), x, np.nanmedian(x, 0))
    x = (x - x.mean(0)) / np.maximum(x.std(0), 1e-9)
    return np.c_[np.ones(len(x)), x, x[:, :4] ** 2, none]


if __name__ == "__main__":
    best = {}

    def keep(head, seq):
        if head:
            g, s = head[5], "".join(seq).upper()
            if len(s) > best.get(g, (0,))[0]:
                f = lambda q: (q.count("G") + q.count("C")) / max(len(q), 1)           # noqa: E731
                best[g] = (len(s), f(s), f(s[-500:]))
    head, seq = None, []
    with gzip.open(REF / "gencode46_transcripts/gencode.v46.pc_transcripts.fa.gz", "rt") as f:
        for line in f:
            if line[0] == ">":
                keep(head, seq)
                head, seq = line[1:].split("|"), []
            else:
                seq.append(line.strip())
    keep(head, seq)
    t = pd.DataFrame.from_dict(best, orient="index", columns=["length", "gc", "gc_end"]).rename_axis("gene")
    p = pd.read_csv(REF / "gene_positions_gencode46.tsv", sep="\t", header=None, usecols=[1, 3, 4], names=["gene", "a", "b"])
    t["span"] = (p.b - p.a + 1).groupby(p.gene).max().reindex(t.index)
    t.to_csv(OUT, sep="\t")
    print(len(t), "genes;", t.describe().round(2).to_string())
    print(t.loc[["ARNTL" if "ARNTL" in t.index else "BMAL1", "DBP", "PER1", "NR1D1", "CLOCK", "CIART", "PER2", "TEF"]].round(2).to_string())
