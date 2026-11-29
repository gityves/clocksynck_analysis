"""A429 step 1: label harmonisation table (Census `cell_type` -> fine type), written before any expression is read.

Rule (registration): synonyms of a type are merged; unspecified parents ("endothelial cell", "fibroblast", "epithelial
cell", "macrophage", ...) stay their own rows; lymphocytes (T, B, NK, plasma, ILC) are pooled as one reference row per
organ. Types enter when the merged fine type has >= 20 adult donors with >= 50 cells in one dataset (step 0 rule, counts
only: `$SCCC_DATA/atlas_inventory/census_normal_primary_grouped.parquet`). Labels not listed in MAP keep their own name as
a fine type, are never merged, and enter only if they reach 20 donors on their own (rows with role "own"). Merges
judged ambiguous are flagged in `note`.

    python a429_labels.py
Output (`../output/a429_labels.csv`): organ, census_cell_type, fine_type, family, role (type | lymphocyte_ref | excluded),
donors_label, datasets_label (this Census label), donors_fine, datasets_fine (merged fine type), enters, note.
"""
import os
from pathlib import Path

import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from step0_feasibility import adult, family as fam0, MIN_CELLS

OUT = Path(__file__).resolve().parents[1] / "output"
SRC = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "atlas_inventory"
import a429_common as C  # noqa: E402

ORGANS, OUT = C.ORGANS, C.OUT
MIN_DONORS = 20

# fine type -> list of Census labels merged into it (synonyms only); note on judgement calls
MERGE = {
    "lung": {
        "AT2": ["pulmonary alveolar type 2 cell"], "AT1": ["pulmonary alveolar type 1 cell"],
        "venous EC": ["vein endothelial cell", "vein endothelial cell of respiratory system"],
        "capillary EC": ["capillary endothelial cell", "pulmonary capillary endothelial cell"],
        "arterial EC": ["pulmonary artery endothelial cell", "endothelial cell of artery"],
        "lymphatic EC": ["endothelial cell of lymphatic vessel", "endothelial cell of respiratory system lymphatic vessel"],
        "ciliated": ["multiciliated columnar cell of tracheobronchial tree", "ciliated cell", "lung multiciliated epithelial cell"],
        "macrophage": ["macrophage", "lung macrophage"],
        "classical monocyte": ["classical monocyte", "CD14-positive monocyte"],
        "fibroblast": ["fibroblast", "fibroblast of lung"],
        "basal": ["basal cell", "respiratory basal cell"],
        "pericyte": ["lung pericyte", "pericyte"],
        "secretory": ["lung secretory cell"],
    },
    "kidney": {
        "proximal tubule": ["epithelial cell of proximal tubule"],
        "TAL": ["kidney loop of Henle thick ascending limb epithelial cell"],
        "DCT": ["kidney distal convoluted tubule epithelial cell"],
        "connecting tubule": ["kidney connecting tubule epithelial cell"],
        "CD principal": ["kidney collecting duct principal cell", "renal principal cell"],
        "CD intercalated": ["kidney collecting duct intercalated cell", "renal intercalated cell"],
        "pericyte": ["renal interstitial pericyte"],
    },
    "liver": {
        "hepatocyte CL": ["centrilobular region hepatocyte"], "hepatocyte MZ": ["midzonal region hepatocyte"],
        "hepatocyte PP": ["periportal region hepatocyte"],
        "sinusoidal EC pericentral": ["endothelial cell of pericentral hepatic sinusoid"],
        "sinusoidal EC periportal": ["endothelial cell of periportal hepatic sinusoid"],
        "sinusoidal EC": ["endothelial cell of hepatic sinusoid"],
    },
    "heart": {
        "fibroblast": ["fibroblast", "fibroblast of cardiac tissue"],
        "endothelial cell": ["endothelial cell", "cardiac endothelial cell"],
        "ventricular myocyte": ["regular ventricular cardiac myocyte"], "atrial myocyte": ["regular atrial cardiac myocyte"],
        "cardiomyocyte": ["cardiac muscle cell"],
        "arterial EC": ["endothelial cell of artery"], "venous EC": ["vein endothelial cell"],
        "capillary EC": ["capillary endothelial cell"], "lymphatic EC": ["endothelial cell of lymphatic vessel"],
        "vascular EC": ["cardiac blood vessel endothelial cell"],
        "neuron": ["neuron", "cardiac neuron"],
    },
    "breast": {
        "fibroblast": ["fibroblast", "fibroblast of mammary gland"],
        "basal-myoepithelial": ["basal-myoepithelial cell of mammary gland", "basal cell"],
    },
    "adipose": {},
    "pancreas": {},
    "small_intestine": {"goblet": ["goblet cell", "small intestine goblet cell"]},
    "muscle": {"slow myofibre": ["slow muscle cell", "type I muscle cell"], "fast myofibre": ["fast muscle cell", "type II muscle cell"]},
    "colon": {
        "goblet": ["goblet cell", "intestine goblet cell", "colon goblet cell"],
        "transit amplifying": ["transit amplifying cell", "transit amplifying cell of colon"],
        "crypt stem": ["intestinal crypt stem cell of colon", "intestinal crypt stem cell"],
        "epithelial cell": ["epithelial cell", "intestinal epithelial cell"],
        "macrophage": ["macrophage", "gastrointestinal tract (lamina propria) macrophage"],
        "enterocyte": ["enterocyte"], "absorptive": ["gut absorptive cell"], "colonocyte": ["colonocyte"],
    },
}
NOTE = {
    ("lung", "lung macrophage"): "merged into macrophage (organ-specific synonym of the unspecified parent); ambiguous",
    ("lung", "CD14-positive monocyte"): "merged into classical monocyte (marker-based synonym); ambiguous",
    ("lung", "endothelial cell of artery"): "merged with pulmonary artery EC; arteriole EC kept apart",
    ("lung", "ciliated cell"): "merged with multiciliated labels (all ciliated airway cells); ambiguous",
    ("lung", "pericyte"): "merged with lung pericyte",
    ("lung", "alveolar capillary type 1 endothelial cell"): "aerocyte (aCap) vs gCap not resolved by Census labels; kept apart",
    ("lung", "alveolar capillary type 2 endothelial cell"): "aerocyte (aCap) vs gCap not resolved by Census labels; kept apart",
    ("lung", "pulmonary alveolar epithelial cell"): "unspecified AT1 / AT2 parent; own row",
    ("lung", "club cell"): "step 0 family keyword misfiles club cell as lymphocyte ('b cell'); epithelial here",
    ("lung", "elicited macrophage"): "own row (2 datasets)",
    ("lung", "lung secretory cell"): "not merged with club cell (separate Census labels); secretory cell (parent) own row",
    ("kidney", "kidney proximal convoluted tubule epithelial cell"): "PCT is a segment of proximal tubule; not merged; ambiguous",
    ("kidney", "epithelial cell of proximal tubule segment 3"): "segment of proximal tubule; not merged",
    ("kidney", "kidney connecting tubule principal cell"): "CNT principal; not merged with CNT or CD principal",
    ("kidney", "renal intercalated cell"): "merged with CD intercalated (unspecified alpha / beta)",
    ("kidney", "kidney interstitial cell"): "step 0 family says parenchyma; stromal in biology; own row",
    ("kidney", "mononuclear phagocyte"): "myeloid (step 0 misfiled as parenchyma)",
    ("liver", "hepatocyte"): "unspecified parent; own row (19 donors)",
    ("liver", "mononuclear phagocyte"): "myeloid (step 0 misfiled as parenchyma)",
    ("heart", "cardiac endothelial cell"): "merged with endothelial cell (organ-specific synonym of parent); ambiguous",
    ("heart", "cardiac neuron"): "merged with neuron",
    ("heart", "epicardial adipocyte"): "kept apart from adipocyte",
    ("heart", "neural cell"): "unspecified parent; own row",
    ("colon", "intestinal epithelial cell"): "merged with epithelial cell (unspecified parent)",
    ("colon", "stem cell"): "unspecified stem parent; own row, not merged into crypt stem; H429.2 pools by donor-weighted mean at scoring",
    ("colon", "gut absorptive cell"): "absorptive; kept as its own row, pooled with enterocyte / colonocyte only at scoring (H429.2)",
    ("colon", "early colonocyte"): "less differentiated; not merged with colonocyte",
    ("colon", "BEST4+ enterocyte"): "own row",
    ("breast", "basal cell"): "merged with basal-myoepithelial (mammary basal cells are myoepithelial); ambiguous",
    ("breast", "fibroblast of mammary gland"): "merged with fibroblast",
    ("muscle", "type I muscle cell"): "merged with slow muscle cell (synonym)",
    ("muscle", "type II muscle cell"): "merged with fast muscle cell (synonym)",
    ("adipose", "preadipocyte"): "adipocyte lineage; parenchyma family kept",
    ("breast", "leukocyte"): "unspecified immune parent; myeloid family by keyword; own row",
    ("colon", "gastrointestinal tract (lamina propria) macrophage"): "merged with macrophage",
}
FAMILY = {"fibro/adipogenic progenitor cell": "stromal-vascular", "mesenchymal stem cell of adipose tissue": "stromal-vascular",
          "mesenchymal stem cell": "stromal-vascular", "club cell": "parenchyma/epithelial", "mononuclear phagocyte": "myeloid/blood", "kidney interstitial cell": "stromal-vascular",
          "plasmacytoid dendritic cell": "myeloid/blood", "hepatic pit cell": "lymphocyte"}
LYMPH_EXTRA = {"hepatic pit cell"}  # liver NK cell of the sinusoid


def fam(c: str) -> str:
    return FAMILY.get(c, fam0(c))


def main():
    g = pd.read_parquet(SRC / "census_normal_primary_grouped.parquet")
    g = g[g.development_stage.map(adult) & g.tissue_general.isin([C.tissue(o) for o in ORGANS]) & (g.cell_type != "unknown")]
    g["tissue_general"] = g.tissue_general.map({C.tissue(o): o for o in ORGANS})
    u = g.groupby(["tissue_general", "cell_type", "dataset_id", "donor_id"]).n.sum().reset_index()
    rows = []
    for o in ORGANS:
        uo = u[u.tissue_general == o]
        lab2fine = {l: f for f, ls in MERGE[o].items() for l in ls}
        for lab in sorted(uo.cell_type.unique()):
            fa = fam(lab)
            fine = "lymphocytes" if fa == "lymphocyte" else lab2fine.get(lab, lab)
            rows.append(dict(organ=o, census_cell_type=lab, fine_type=fine, family=fa))
    t = pd.DataFrame(rows)
    # fine-type donor counts: >= 50 cells of the merged fine type in one dataset (sum of its labels within dataset x donor)
    key = u.merge(t, left_on=["tissue_general", "cell_type"], right_on=["organ", "census_cell_type"])
    f = key.groupby(["organ", "fine_type", "dataset_id", "donor_id"]).n.sum().reset_index()
    f = f[f.n >= MIN_CELLS].groupby(["organ", "fine_type"]).agg(donors_fine=("donor_id", "nunique"),
                                                               datasets_fine=("dataset_id", "nunique")).reset_index()
    l = key[key.n >= MIN_CELLS].groupby(["organ", "census_cell_type"]).agg(
        donors_label=("donor_id", "nunique"), datasets_label=("dataset_id", "nunique")).reset_index()
    t = t.merge(f, on=["organ", "fine_type"], how="left").merge(l, on=["organ", "census_cell_type"], how="left")
    for c in ["donors_fine", "datasets_fine", "donors_label", "datasets_label"]:
        t[c] = t[c].fillna(0).astype(int)
    t["role"] = "excluded"
    t.loc[(t.family != "lymphocyte") & (t.donors_fine >= MIN_DONORS), "role"] = "type"
    t.loc[(t.family == "lymphocyte") & (t.donors_fine >= MIN_DONORS), "role"] = "lymphocyte_ref"
    t["enters"] = t.role != "excluded"
    t["note"] = [NOTE.get((o, c), "") for o, c in zip(t.organ, t.census_cell_type)]
    t.loc[(t.role == "excluded") & (t.family != "lymphocyte") & (t.donors_fine < MIN_DONORS), "note"] = \
        t.note.where(t.note != "", "< 20 donors")
    t = t.sort_values(["organ", "role", "fine_type", "donors_label"], ascending=[True, True, True, False])
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_csv(C.LABELS, index=False)
    s = t[t.enters].groupby(["organ", "role"]).fine_type.nunique().unstack(fill_value=0)
    print(s)


if __name__ == "__main__":
    main()
