"""Assemble sources.csv from sources_long.csv (inventory.py) and census_offline_joint.csv (census_offline.py). python -I build_sources.py"""
from pathlib import Path

import numpy as np
import pandas as pd

H = Path(__file__).resolve().parents[1]
R = pd.read_csv(H / "sources_long.csv")
C = pd.read_csv(H / "census_offline_joint.csv")
THR = "pseudobulk >= 50 cells per compartment (A401 MIN_CELLS, as A524 inputs)"
EXCL = ("allcells_16023185", "amultitissuesingle_b617ee1b", "singlecellrnaseque_b6b5ea88", "singlecelltranscri_5af90777",
        "asinglecellandspat_9fddb063", "anintegratedcellat_9f222629", "extendedgbmap_56c4912d", "freshsamples_6c87755e")
CODE = {"COAD/READ": "COAD", "LUAD?": "LUAD", "GBM/LGG": "GBM"}


def med(r):
    f = lambda x: "NA" if pd.isna(x) else f"{x:.0f}"  # noqa: E731
    return f"epi {f(r.median_cells_epi)} / fib {f(r.median_cells_fib)} / endo {f(r.median_cells_endo)} / mural {f(r.median_cells_mural)}"


rows = []
for r in R.itertuples():
    adj = r.family_key == "adj"
    if adj and r.n_donors_epi_fib_only == 0:
        continue
    notes = [f"n with epi+fib+endo {r.n_epi_fib_endo}", f"epi {r.n_donors_epi}, fib {r.n_donors_fib}, endo {r.n_donors_endo}, mural {r.n_donors_mural} donors"]
    ex = any(e in str(r.src) for e in EXCL)
    if adj:
        if ex:
            notes.append("copy / duplicate of another source, do not add")
        notes.append("A149 class-level 'epithelial' of the adjacent-normal sample; mural may be absent because the legacy tables keep a compartment "
                     "only if present in >= 60% of patients or >= 6 patients")
        same = f"{'yes' if r.n_same_patients_as_A524_epi_fib > 0 else 'no'}: {int(r.n_same_patients_as_A524_all_four)} (all four) / {int(r.n_same_patients_as_A524_epi_fib)} (epi+fib) A524 patients"
        canc = CODE.get(r.cancer, r.cancer)
    else:
        same = "no (different donors)"
        canc = r.cancer
        if getattr(r, "n_all_four_pooled_ids", 0) and r.n_all_four_pooled_ids > 0:
            notes.append(f"{int(r.n_all_four_pooled_ids)} all-four units are pooled multiplexed ids")
        if "Census" in r.source:
            notes.append("Census 'donor' = dataset|donor_id; types limited to the A429 label table (types with >= 20 donors); several fine types per family summed")
    rows.append(dict(cancer=canc, organ=r.organ, source=r.source, sample_type=r.sample_type,
                     n_donors_with_all_four=int(r.n_donors_with_all_four), thresholds=THR,
                     n_donors_epi_fib_only=int(r.n_donors_epi_fib_only), median_cells_per_compartment=med(r),
                     same_patients_as_A524=same, chemistry_assay=r.assay if isinstance(r.assay, str) else "", epithelial_label=r.epithelial_label,
                     n_epi_fib_endo=int(r.n_epi_fib_endo), n_epi=int(r.n_donors_epi), n_fib=int(r.n_donors_fib), n_endo=int(r.n_donors_endo),
                     n_mural=int(r.n_donors_mural), notes="; ".join(notes)))

MAP = {"stomach": ("STAD", "stomach"), "esophagus": ("ESCA", "oesophagus"), "fallopian tube": ("OV", "fallopian tube"),
       "ovary": ("OV", "ovary (surface epithelium types not separable)"), "uterus": ("CESC (only if cervix is separable; Census has 1 'uterine cervix' donor)", "uterus"),
       "prostate gland": ("PRAD", "prostate"), "bladder organ": ("BLCA", "bladder"), "thyroid gland (endocrine gland)": ("THCA", "thyroid"),
       "skin of body": ("-", "skin"), "respiratory system": ("LUAD (airway)", "airway"), "colon": ("COAD", "colon"), "large intestine": ("COAD", "large intestine"),
       "small intestine": ("-", "small intestine"), "pancreas": ("PAAD", "pancreas"), "liver": ("LIHC", "liver"), "kidney": ("KIRC", "kidney"),
       "lung": ("LUAD", "lung"), "breast": ("BRCA", "breast"), "tongue": ("HNSC", "tongue"), "mucosa (gingiva)": ("HNSC", "gingiva"),
       "exocrine gland": ("-", "exocrine (salivary)"), "nose": ("-", "nose"), "esophagogastric junction": ("ESCA/STAD", "EGJ"), "ovary_": ("", "")}
for r in C.itertuples():
    if r.census_tissue not in MAP:
        continue
    cn, org = MAP[r.census_tissue]
    rows.append(dict(cancer=cn, organ=org, source="CELLxGENE Census 2025-11-08 normal primary adult obs counts (NOT pulled locally unless listed above): "
                     "atlas_inventory/census_normal_primary_grouped.parquet", sample_type="healthy donor (Census disease == normal)",
                     n_donors_with_all_four=int(r.n_all_four), thresholds="family >= 50 cells per dataset x donor (summed over its cell types; looser than A429 fine-type rule)",
                     n_donors_epi_fib_only=int(r.n_epi_fib), median_cells_per_compartment="not computed (counts only)", same_patients_as_A524="no",
                     chemistry_assay="Census (see datasets)", epithelial_label="regex epithelium: " + str(r.epi_types)[:120],
                     n_epi_fib_endo=int(r.n_epi_fib_endo), n_epi=int(r.n_donor_datasets_epi), n_fib=int(r.n_fib), n_endo=int(r.n_endo), n_mural=int(r.n_mural),
                     notes=f"offline cached counts; {int(r.n_datasets_all_four)} dataset(s) hold the all-four donors; units are dataset|donor"))
S = pd.DataFrame(rows)
S.to_csv(H / "sources.csv", index=False)
print(len(S))
