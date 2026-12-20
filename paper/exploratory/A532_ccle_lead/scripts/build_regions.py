"""A532 region builder: per-gene spliced and direct-intron regions (GENCODE v29 comprehensive, primary assembly).

Definitions (as registered in A532, coverage is unstranded):
  spliced   = union of the gene's exons minus bases that lie in an exon of any other gene (either strand);
  unspliced = "direct introns": bases inside the gene body (gene start-end) that are outside every exon of ANY gene
              (exons of all genes widened by TRIM = 10 bp on each side, i.e. 10 bp trimmed at each exon boundary) and
              outside the body of every other gene (either strand).
Outputs (OUT = $SCCC_DATA/recount3_a532/regions):
  regions.parquet     one row per interval: gene_id, kind ('spl'/'unspl'), chrom, start0, end0 (0-based half-open)
  gene_regions.csv    gene_id, gene_name, gene_type, chrom, strand, n_spl_bases, n_unspl_bases, flag_lt1kb_intron
A copy of gene_regions.csv goes to paper/exploratory/A532_ccle_lead/output/inventory/.
Run: python build_regions.py
"""
from __future__ import annotations

import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
GTF = D / "gencode_v29" / "gencode.v29.annotation.gtf.gz"
OUT = D / "recount3_a532" / "regions"
INV = Path(__file__).resolve().parents[1] / "output" / "inventory"
TRIM = 10
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
_attr = {k: re.compile(k + r' "([^"]+)"') for k in ("gene_id", "gene_name", "gene_type")}


def read_gtf():
    genes, exons = [], []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] == "gene":
                a = {k: r.search(f[8]).group(1) for k, r in _attr.items()}
                genes.append((a["gene_id"], a["gene_name"], a["gene_type"], f[0], f[6], int(f[3]) - 1, int(f[4])))
            elif f[2] == "exon":
                exons.append((_attr["gene_id"].search(f[8]).group(1), f[0], int(f[3]) - 1, int(f[4])))
    g = pd.DataFrame(genes, columns=["gene_id", "gene_name", "gene_type", "chrom", "strand", "start0", "end0"])
    e = pd.DataFrame(exons, columns=["gene_id", "chrom", "start0", "end0"])
    return g, e


def diff_cover(n, starts, ends, dtype=np.int16):
    """number of intervals covering each base."""
    d = np.zeros(n + 1, dtype=dtype)
    np.add.at(d, starts, 1)
    np.add.at(d, ends, -1)
    return np.cumsum(d[:-1], dtype=dtype)


def runs(mask, offset):
    """(start0, end0) of True runs of a boolean vector."""
    m = np.concatenate([[False], mask, [False]]).astype(np.int8)
    dm = np.diff(m)
    return np.flatnonzero(dm == 1) + offset, np.flatnonzero(dm == -1) + offset


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    INV.mkdir(parents=True, exist_ok=True)
    g, e = read_gtf()
    g = g[g.chrom.isin(CHROMS)].reset_index(drop=True)
    e = e[e.gene_id.isin(g.gene_id)]
    rows, stats = [], []
    for chrom in CHROMS:
        gc = g[g.chrom == chrom]
        ec = e[e.chrom == chrom]
        if gc.empty:
            continue
        n = int(max(gc.end0.max(), ec.end0.max())) + TRIM + 2
        # per-gene merged exon union
        merged = {}
        for gid, sub in ec.groupby("gene_id"):
            s, en = sub.start0.values, sub.end0.values
            o = np.argsort(s)
            s, en = s[o], en[o]
            ms, me = [s[0]], [en[0]]
            for a, b in zip(s[1:], en[1:]):
                if a <= me[-1]:
                    me[-1] = max(me[-1], b)
                else:
                    ms.append(a)
                    me.append(b)
            merged[gid] = (np.array(ms), np.array(me))
        allS = np.concatenate([v[0] for v in merged.values()])
        allE = np.concatenate([v[1] for v in merged.values()])
        exon_n = diff_cover(n, allS, allE)  # number of genes with an exon on each base (merged per gene)
        exon_wide = diff_cover(n, np.maximum(allS - TRIM, 0), np.minimum(allE + TRIM, n)) > 0
        body_n = diff_cover(n, gc.start0.values, gc.end0.values)
        for r in gc.itertuples(index=False):
            lo, hi = r.start0, r.end0
            spl = np.zeros(hi - lo, bool)
            if r.gene_id in merged:
                for a, b in zip(*merged[r.gene_id]):
                    spl[a - lo:b - lo] = True
            spl &= exon_n[lo:hi] == 1
            uns = (~exon_wide[lo:hi]) & (body_n[lo:hi] == 1)
            for kind, m in (("spl", spl), ("unspl", uns)):
                s0, e0 = runs(m, lo)
                rows.append(pd.DataFrame({"gene_id": r.gene_id, "kind": kind, "chrom": chrom, "start0": s0, "end0": e0}))
            stats.append((r.gene_id, int(spl.sum()), int(uns.sum())))
        print(chrom, len(gc), "genes", flush=True)
    reg = pd.concat(rows, ignore_index=True)
    reg["kind"] = reg.kind.astype("category")
    reg.to_parquet(OUT / "regions.parquet", index=False)
    st = pd.DataFrame(stats, columns=["gene_id", "n_spl_bases", "n_unspl_bases"])
    gr = g.drop(columns=["start0", "end0"]).merge(st, on="gene_id")
    gr["flag_lt1kb_intron"] = gr.n_unspl_bases < 1000
    gr.to_csv(OUT / "gene_regions.csv", index=False)
    gr.to_csv(INV / "gene_regions.csv", index=False)
    print(len(gr), "genes;", int((~gr.flag_lt1kb_intron).sum()), "with >= 1 kb direct intron;", len(reg), "intervals")


if __name__ == "__main__":
    main()
