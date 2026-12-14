"""Metadata-only dump: cells per (source, patient, sample, sample_type, extra obs fields, cell type) from GEO h5ad obs,
GEO pseudobulk meta columns, Census / Bassez pseudobulk meta columns. No expression is read."""
import sys, glob
from pathlib import Path
import anndata, pandas as pd, pyarrow.parquet as pq
D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUT = Path(__file__).resolve().parents[1] / "scratch"
don = pd.read_csv(Path(__file__).resolve().parents[2] / "output/a441/cache/donors.csv")
srcs = sorted(don.source.unique())
EX = ["tissue_label", "sample_origin", "lesion", "tumour_layer", "specimen", "subsite", "pathology", "recurrence", "modality",
      "histology", "stage", "mvi", "processing_type", "treatment", "treatment_record", "gsm", "sorting"]
rows = []
for s in srcs:
    f = D / f"geo/{s}/{s}.h5ad"
    if f.exists():
        o = anndata.read_h5ad(f, backed="r").obs
        ex = [c for c in EX if c in o]
        ct = "author_cell_type"
        g = o.groupby(["patient", "sample", "sample_type"] + ex + [ct], observed=True).size().rename("n").reset_index()
        g["source"] = s; g["kind"] = "geo_h5ad"; rows.append(g.rename(columns={ct: "celltype"}))
        continue
    f = D / f"geo_tumour_a401/{s}/pseudobulk.parquet"
    if f.exists():
        cols = [c for c in pq.read_schema(f).names[:14]]
        meta = [c for c in cols if c in ("donor", "sample", "compartment", "stratum", "n_cells", "timepoint", "units")]
        t = pq.read_table(f, columns=meta).to_pandas(); t["source"] = s; t["kind"] = "geo_pb"; rows.append(t)
        continue
    f = D / f"cellxgene_tumour_a401/{s}.parquet"
    if f.exists():
        meta = [c for c in pq.read_schema(f).names[:14] if c in ("donor", "compartment", "stratum", "n_cells", "disease", "tissue", "tissue_general", "timepoint", "sample")]
        t = pq.read_table(f, columns=meta).to_pandas(); t["source"] = s; t["kind"] = "census_pb"; rows.append(t); continue
    print("no file", s)
pd.concat(rows, ignore_index=True).to_pickle(OUT / "obs_dump.pkl")
