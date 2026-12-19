"""A527: joint donor counts of epithelium / fibroblast / endothelium / mural per Census organ, from the cached Census obs counts
(`atlas_inventory/census_normal_primary_grouped.parquet`: dataset x donor x tissue x cell_type counts; no network, no expression).
Adults (step0 rule), a donor-dataset counts for a family with >= 50 cells summed over its cell types. Run: python -I census_offline.py"""
import re
import sys
from pathlib import Path

import pandas as pd

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/atlas_inventory/census_normal_primary_grouped.parquet")
OUT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "celltype_organ_atlas/scripts"))
from step0_feasibility import adult  # noqa: E402

g = pd.read_parquet(D)
g = g[g.development_stage.map(adult) & (g.cell_type != "unknown")]
EPI = re.compile(r"epithel|urothel|keratinocyte|foveolar|secretory|peg cell|ciliated|goblet|enterocyte|colonocyte|hepatocyte|acinar|"
                 r"ductal|thyrocyte|thyroid follicular|luminal|basal cell|mucous neck|peptic|parietal|chief cell|squamous|club cell|"
                 r"type ii pneumocyte|type i pneumocyte|alveolar type|paneth|stem cell|transit amplifying|absorptive|tuft|glandular|duct cell|proximal tubule|"
                 r"kidney (loop|distal|collecting)|collecting duct|hillock", re.I)
NOT_EPI = re.compile(r"fibroblast|endotheli|smooth muscle|pericyte|mural|perivascular|stromal|T cell|B cell|macrophage|monocyte|myeloid|"
                     r"natural killer|plasma|mast|dendritic|neutrophil|leukocyte|lymph|myoepithelial|decidual|theca|granulosa|thymic|thymocyte", re.I)
FIB = re.compile(r"fibroblast|stromal cell|myofibroblast|stellate", re.I)
ENDO = re.compile(r"endotheli", re.I)
MUR = re.compile(r"pericyte|smooth muscle|mural|perivascular|contractile", re.I)


def fam(c):
    if ENDO.search(c) and "lymph" not in c.lower():
        return "endo"
    if MUR.search(c):
        return "mural"
    if FIB.search(c) and not re.search(r"ovary", c):  # 'stromal cell of ovary' kept as fibroblast below
        return "fib"
    if "stromal cell" in c.lower():
        return "fib"
    if EPI.search(c) and not NOT_EPI.search(c):
        return "epi"
    return None


g["fam"] = g.cell_type.map(fam)
g = g.dropna(subset=["fam"])
g["unit"] = g.dataset_id + "|" + g.donor_id
SEL = {"stomach": ("stomach", None), "esophagus": ("esophagus", None), "esophagogastric junction": ("esophagogastric junction", None),
       "fallopian tube": ("fallopian tube", None), "ovary": ("ovary", None), "uterus": ("uterus", None),
       "prostate gland": ("prostate gland", None), "bladder organ": ("bladder organ", None), "urinary bladder": ("urinary bladder", None),
       "thyroid gland (endocrine gland)": ("endocrine gland", "thyroid gland"), "exocrine gland": ("exocrine gland", None),
       "skin of body": ("skin of body", None), "respiratory system": ("respiratory system", None), "nose": ("nose", None),
       "colon": ("colon", None), "large intestine": ("large intestine", None), "intestine": ("intestine", None),
       "small intestine": ("small intestine", None), "pancreas": ("pancreas", None), "liver": ("liver", None), "kidney": ("kidney", None),
       "lung": ("lung", None), "breast": ("breast", None), "tongue": ("tongue", None), "mucosa (gingiva)": ("mucosa", "gingiva")}
rows = []
for name, (tg, tis) in SEL.items():
    s = g[g.tissue_general == tg]
    if tis:
        s = s[s.tissue == tis]
    p = s.groupby(["unit", "fam"]).n.sum().unstack(fill_value=0).reindex(columns=["epi", "fib", "endo", "mural"], fill_value=0)
    ok = p >= 50
    rows.append(dict(census_tissue=name, n_donor_datasets_epi=int(ok.epi.sum()), n_fib=int(ok.fib.sum()), n_endo=int(ok.endo.sum()),
                     n_mural=int(ok.mural.sum()), n_all_four=int(ok.all(axis=1).sum()),
                     n_epi_fib_endo=int((ok.epi & ok.fib & ok.endo).sum()), n_epi_fib=int((ok.epi & ok.fib).sum()),
                     n_datasets_all_four=int(s[s.unit.isin(ok.index[ok.all(axis=1)])].dataset_id.nunique()),
                     epi_types=";".join(sorted(s[s.fam == "epi"].cell_type.unique()))[:200]))
R = pd.DataFrame(rows)
R.to_csv(OUT / "census_offline_joint.csv", index=False)
print(R.drop(columns="epi_types").to_string())
