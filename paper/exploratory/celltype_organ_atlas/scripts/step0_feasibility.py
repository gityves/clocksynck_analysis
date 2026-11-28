"""Cell-type clock map per organ, step 0 (feasibility from cell counts only; no expression read), 2026-11-28.

Census inventory of normal primary data (`$SCCC_DATA/atlas_inventory/census_normal_primary_grouped.parquet`: dataset x
donor x tissue_general x cell_type x assay counts). Adult donors (>= 18 years or an adult / decade stage label; unknown excluded), counts summed
over assays and tissues within dataset x donor x organ x cell type; a donor counts for a type when it has >= 50 cells of
it in one dataset (A17 minimum). Families by keyword (lymphocyte, myeloid / blood, stromal-vascular, parenchyma /
epithelial). Census labels are author-level: synonyms (e.g. "fibroblast" and "fibroblast of mammary gland") are not
merged here.

    python -I step0_feasibility.py
Outputs (`../output/`): step0_types.csv (organ x cell type: donors, datasets, family), step0_organs.csv.
"""
import os
import re
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
SRC = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "atlas_inventory"
MIN_CELLS = 50
NOT_ORGANS = {"blood", "bone marrow", "lymph node", "spleen", "brain", "central nervous system", "eye", "placenta",
              "mucosa", "embryo", "immune system", "milk"}


def family(c: str) -> str:
    c = c.lower()
    if re.search(r"\bt cell|b cell|natural killer|\bnk\b|plasma|lymphocyte|innate lymphoid|thymocyte|t-helper|"
                 r"regulatory t|gamma-delta|mucosal invariant", c):
        return "lymphocyte"
    if re.search(r"macrophage|monocyte|dendritic|mast cell|neutrophil|granulocyte|myeloid|microglia|kupffer|basophil|"
                 r"eosinophil|erythro|platelet|megakaryocyte|hematopoietic|leukocyte", c):
        return "myeloid/blood"
    if re.search(r"fibroblast|endotheli|pericyte|smooth muscle|mural|mesothel|stromal|adventitial|perivascular|"
                 r"stellate", c):
        return "stromal-vascular"
    return "parenchyma/epithelial"


def adult(stage: str) -> bool:
    """>= 18 years, or an adult / decade label from the third decade on; unknown, fetal and child stages excluded."""
    m = re.fullmatch(r"(\d+)-year-old stage", stage)
    if m:
        return int(m.group(1)) >= 18
    return bool(re.search(r"adult|(third|fourth|fifth|sixth|seventh|eighth|ninth) decade|80 year-old and over|"
                          r"middle aged|late adult", stage))


def main():
    g = pd.read_parquet(SRC / "census_normal_primary_grouped.parquet")
    g = g[g.development_stage.map(adult)]
    u = g.groupby(["tissue_general", "cell_type", "dataset_id", "donor_id"]).n.sum().reset_index()
    u = u[(u.n >= MIN_CELLS) & ~u.tissue_general.isin(NOT_ORGANS) & (u.cell_type != "unknown")]
    t = u.groupby(["tissue_general", "cell_type"]).agg(donors=("donor_id", "nunique"),
                                                       datasets=("dataset_id", "nunique")).reset_index()
    t["family"] = t.cell_type.map(family)
    t = t.sort_values(["tissue_general", "donors"], ascending=[True, False])
    t.to_csv(OUT / "step0_types.csv", index=False)
    nl = t[t.family != "lymphocyte"]
    o = nl.groupby("tissue_general").apply(lambda x: pd.Series({
        "types_ge20": int((x.donors >= 20).sum()), "types_ge10": int((x.donors >= 10).sum()),
        "stromal_vascular_ge20": int(((x.donors >= 20) & (x.family == "stromal-vascular")).sum()),
        "parenchyma_ge20": int(((x.donors >= 20) & (x.family == "parenchyma/epithelial")).sum()),
        "max_datasets": int(x.datasets.max())})).sort_values("types_ge20", ascending=False)
    o.to_csv(OUT / "step0_organs.csv")
    print(o.head(15).to_string())


if __name__ == "__main__":
    main()
