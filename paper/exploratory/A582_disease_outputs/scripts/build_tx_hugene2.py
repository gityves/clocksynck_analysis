"""Workaround for bundle.platform_symbols on Affymetrix HuGene 2.0 ST (GPL16686): its GEO table has no symbol column.
Probe -> symbol from the probe's RefSeq accession (GB_ACC) via UCSC hg19 refGene, else from a unique same-strand overlap with a refGene locus."""
import gzip
import io
import numpy as np
import pandas as pd
import bundle as B

REFGENE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz"


def install(name: str, gpl: str = "GPL16686") -> None:
    ref = pd.read_csv(gzip.open(B.fetch(name, REFGENE), "rt"), sep="\t", header=None, usecols=[1, 2, 3, 4, 5, 12],
                      names=["acc", "chrom", "strand", "start", "end", "sym"])
    B.fetch(name, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=data", f"{gpl}_table.txt")
    text = (B.raw(name) / f"{gpl}_table.txt").read_text(errors="replace")
    t = pd.read_csv(io.StringIO(text.partition("!platform_table_begin\n")[2].partition("!platform_table_end")[0]), sep="\t", dtype=str).set_index("ID")
    ref["acc"] = ref.acc.str.split(".").str[0]
    by_acc = ref.drop_duplicates("acc").set_index("acc").sym
    s = t.GB_ACC.str.split(".").str[0].map(by_acc)
    # RANGE_GB is NC_0000NN.v; autosomes NN, 23 = X, 24 = Y
    num = t.RANGE_GB.str.extract(r"NC_0*(\d+)\.")[0].astype(float)
    t["chrom"] = num.map(lambda k: "chrX" if k == 23 else "chrY" if k == 24 else f"chr{int(k)}" if k == k else None)
    g = ref.groupby(["sym", "chrom", "strand"]).agg(start=("start", "min"), end=("end", "max")).reset_index()
    todo = t[s.isna() & t.RANGE_START.notna()]
    for (c, st), p in todo.groupby(["chrom", "RANGE_STRAND"]):
        gg = g[(g.chrom == c) & (g.strand == st)]
        if gg.empty:
            continue
        ps, pe = p.RANGE_START.astype(float).to_numpy()[:, None], p.RANGE_END.astype(float).to_numpy()[:, None]
        hit = (ps <= gg.end.to_numpy()[None]) & (pe >= gg.start.to_numpy()[None])
        one = hit.sum(1) == 1
        s.loc[p.index[one]] = gg.sym.to_numpy()[hit[one].argmax(1)]
    print(f"{gpl}: {s.notna().sum()} of {len(s)} probes with a symbol")
    B.platform_symbols = lambda name, gpl, _s=s.fillna(""): _s
