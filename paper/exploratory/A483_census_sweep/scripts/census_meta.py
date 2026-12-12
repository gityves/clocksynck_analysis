"""Census sweep, step 1 (metadata only, no expression): cell counts per dataset x donor x disease x tissue x cell type x
assay (+ sex, development stage, summed raw counts) of the CELLxGENE Census, primary data, tissue samples.

Runs in `census_env` (network). Output: output/census_groups.parquet, output/census_datasets.csv.

    python census_meta.py [--version 2025-11-08]
"""
import argparse
import time
from pathlib import Path

import cellxgene_census as cc
import pandas as pd

OUT = Path(__file__).resolve().parent.parent / "output"
COLS = ["dataset_id", "donor_id", "disease", "tissue_general", "tissue", "cell_type", "assay", "sex",
        "development_stage", "raw_sum"]
KEYS = COLS[:-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="2025-11-08")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    parts = []
    with cc.open_soma(census_version=a.version) as c:
        c["census_info"]["datasets"].read().concat().to_pandas().to_csv(OUT / "census_datasets.csv", index=False)
        it = c["census_data"]["homo_sapiens"].obs.read(
            value_filter="is_primary_data == True and tissue_type == 'tissue'", column_names=COLS)
        n = 0
        for i, tbl in enumerate(it):
            df = tbl.to_pandas()
            n += len(df)
            g = df.groupby(KEYS, observed=True).agg(n_cells=("raw_sum", "size"), raw_sum=("raw_sum", "sum")).reset_index()
            parts.append(g)
            if i % 20 == 0:
                print(time.strftime("%H:%M:%S"), f"{n:,} cells, {len(parts)} chunks", flush=True)
    G = pd.concat(parts).groupby(KEYS, observed=True)[["n_cells", "raw_sum"]].sum().reset_index()
    G.to_parquet(OUT / "census_groups.parquet")
    print(time.strftime("%H:%M:%S"), f"done: {n:,} cells, {len(G):,} groups, {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
