"""A429 shared pieces: the cell request (Census obs metadata -> adult normal primary cells of the mapped types), paths.

Request rule: Census 2025-11-08, `is_primary_data` and `disease == 'normal'`, organs of `a429_labels.csv`, adult donors
(step 0 `adult`), Census cell_type in the label table with `enters`, then per organ x dataset x donor the majority assay
(the stratum is dataset|assay and a donor keeps one assay), then groups donor x dataset x fine type with >= 50 cells.
No expression is read here. Runs in `census_env` (obs query) with `$SCCC_DATA` set.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from step0_feasibility import adult  # noqa: E402

# Batch (env A429_BATCH): a429 = the five A429 organs; a442 = the A442 replication organs. Organ keys are short names;
# TISSUE maps them to Census tissue_general.
BATCH = os.environ.get("A429_BATCH", "a429")
BATCHES = {"a429": ["lung", "kidney", "liver", "heart", "colon"],
           "a442": ["breast", "adipose", "pancreas", "small_intestine", "muscle"]}
TISSUE = {"adipose": "adipose tissue", "small_intestine": "small intestine", "muscle": "musculature"}
OUT = HERE.parents[0] / "output" / ("" if BATCH == "a429" else BATCH)
DATA = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
DEST = DATA / "cells" / f"{BATCH}_celltype_map"
VERSION = "2025-11-08"
ORGANS = BATCHES[BATCH]
LABELS, SETS = OUT / f"{BATCH}_labels.csv", OUT / f"{BATCH}_sets.csv"


def tissue(o: str) -> str:
    return TISSUE.get(o, o)
MIN_CELLS = 50
ALIAS = {"BMAL1": "ARNTL", "CHRONO": "CIART", "C1ORF51": "CIART"}


def request(refresh: bool = False) -> pd.DataFrame:
    """Cell request table: soma_joinid, organ, dataset_id, donor_id, assay, cell_type, fine_type, role (cached)."""
    f = DEST / "request.parquet"
    if f.exists() and not refresh:
        return pd.read_parquet(f)
    import cellxgene_census as cc
    census = cc.open_soma(census_version=VERSION)
    try:
        obs = census["census_data"]["homo_sapiens"].obs.read(
            value_filter=f"tissue_general in {[tissue(o) for o in ORGANS]} and is_primary_data == True and disease == 'normal'",
            column_names=["soma_joinid", "dataset_id", "donor_id", "tissue_general", "cell_type", "development_stage",
                          "assay", "suspension_type"]).concat().to_pandas()
    finally:
        census.close()
    for c in ("dataset_id", "donor_id", "tissue_general", "cell_type", "development_stage", "assay", "suspension_type"):
        obs[c] = obs[c].astype(str)
    obs = obs[obs.development_stage.map(adult)]
    obs["tissue_general"] = obs.tissue_general.map({tissue(o): o for o in ORGANS})
    lab = pd.read_csv(LABELS)
    lab = lab[lab.enters][["organ", "census_cell_type", "fine_type", "role"]]
    m = obs.merge(lab, left_on=["tissue_general", "cell_type"], right_on=["organ", "census_cell_type"])
    n = m.groupby(["organ", "dataset_id", "donor_id", "assay"]).size().reset_index(name="n").sort_values(["n", "assay"])
    maj = n.drop_duplicates(["organ", "dataset_id", "donor_id"], keep="last")[["organ", "dataset_id", "donor_id", "assay"]]
    m = m.merge(maj, on=["organ", "dataset_id", "donor_id", "assay"])
    m = m[m.groupby(["organ", "dataset_id", "donor_id", "fine_type"]).soma_joinid.transform("size") >= MIN_CELLS]
    m = m.drop(columns=["tissue_general", "census_cell_type"]).sort_values("soma_joinid").reset_index(drop=True)
    DEST.mkdir(parents=True, exist_ok=True)
    m.to_parquet(f)
    return m


def var_table(exp) -> pd.DataFrame:
    """Census var: soma_joinid, feature_name, canonical symbol (first occurrence wins)."""
    v = exp.ms["RNA"].var.read(column_names=["soma_joinid", "feature_name"]).concat().to_pandas()
    v["sym"] = v.feature_name.astype(str).str.upper().map(lambda s: ALIAS.get(s, s))
    return v
