"""A566: NYGC / Target ALS post-mortem bulk RNA-seq (GSE153960) as a donor x region table. No case-control statistic.
Counts: RSEM expected counts, Ensembl ids -> symbols (GENCODE v29 gene names, duplicates summed). Samples map to
GEO samples by `sample id alt` (CGND-HRA id) of the two series matrices. Compartment = region; donor = subject id.
Run with `python -I`: it reads untrusted files; paths are arguments.

    python -I build.py <dir with the downloads> <gtf.gz> <out dir>
"""
import gzip, re, sys
from pathlib import Path
import pandas as pd

src, gtf, out = map(Path, sys.argv[1:4])
meta = []
for f in sorted(src.glob("*series_matrix.txt.gz")):
    rows = {}
    for line in gzip.open(f, "rt"):
        if line.startswith("!Sample_geo_accession"):
            rows["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            k = v[0].split(": ", 1)[0]
            rows[k] = [x.split(": ", 1)[1] if ": " in x else "" for x in v]
    meta.append(pd.DataFrame(rows).assign(series=f.name.split("-")[1].split("_")[0]))
meta = pd.concat(meta, ignore_index=True)
print(meta.columns.tolist(), len(meta))
meta = meta.drop_duplicates("sample id alt").set_index("sample id alt")
counts = pd.read_csv(next(src.glob("*Gene_counts*.gz")), sep="\t")
if counts.columns[0] != "EnsemblID":
    raise SystemExit("unexpected header")
counts = counts.set_index("EnsemblID")
print("counts", counts.shape, counts.index[:2].tolist())
names = {}
for line in gzip.open(gtf, "rt"):
    if line[0] != "#":
        p = line.split("\t")
        if p[2] == "gene":
            gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1)
            names[gid.split(".")[0]] = re.search(r'gene_name "([^"]+)"', p[8]).group(1)  # version-free
sym = counts.index.map(lambda e: names.get(e.split(".")[0]))
print("unmapped genes", int(pd.isna(sym).sum()))
counts = counts[~pd.isna(sym)]
counts.index = sym[~pd.isna(sym)]
counts = counts.groupby(level=0).sum().T
counts = counts.rename(columns={"BMAL1": "ARNTL"})
cols = counts.columns
ids = [c for c in counts.index]
known = [i for i in ids if i in meta.index]
print("samples with metadata", len(known), "of", len(ids), "; missing e.g.", [i for i in ids if i not in meta.index][:5])
counts = counts.loc[known]
m = meta.loc[known]
tab = pd.DataFrame(dict(donor=m["subject id"].to_numpy(), compartment="brain:" + m["tissue"].str.replace(" ", "_").to_numpy(),
                        stratum=(m["project"].str.replace(" ", "_") + "|" + m["library preparation method"].str.replace(" ", "_")).to_numpy(),
                        depth=counts.sum(axis=1).to_numpy()))
tab = pd.concat([tab.reset_index(drop=True), counts.round().astype(int).reset_index(drop=True)], axis=1)
tab["n_cells"] = 1
dup = tab.duplicated(["donor", "compartment"]).sum()
print("duplicate donor x region", dup)
tab = tab.drop_duplicates(["donor", "compartment"])
d = m.drop_duplicates("subject id").set_index("subject id")[["group"]]
d = d.loc[tab.donor.unique()]
print("ARNTL nonzero fraction", float((tab.ARNTL > 0).mean()))
out.mkdir(parents=True, exist_ok=True)
tab.to_parquet(out / "als_nygc.parquet"); d.rename_axis("donor").to_parquet(out / "als_nygc_donors.parquet")
print(tab.groupby("compartment").donor.nunique())
print(d.group.value_counts())
