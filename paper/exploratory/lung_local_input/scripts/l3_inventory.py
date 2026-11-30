"""L3 inventory: single-cell sets in which the same donors contribute lung and >= 2 other organs.

Counts only (donors, organs, cell numbers); no expression value is read. Read-only on inputs.

Sources
  census_<collection>  CELLxGENE Census (2025-11-08) normal primary-data groups (donor x dataset x tissue_general x
                        cell_type), `atlas_inventory/census_normal_primary_grouped.parquet`. Every collection with at
                        least one donor with lung + >= 2 other organs is listed (Tabula Sapiens, Eraslan GTEx snRNA,
                        immune aging, cross-tissue immune, HCL, fetal atlas, ...). Donor ids are matched within a
                        collection (ids are unique only there). Organ = Census tissue_general; cell type = Census
                        cell_type; all ages (stage recorded); all cell types, including immune-only sets.
  a429a442              per-cell tables of A429 (lung, kidney, liver, heart, colon) and A442 (breast, adipose, pancreas,
                        small intestine, muscle) restricted to the labelled fine types (adult, majority assay),
                        matched within collection.
Thresholds: an organ is present for a donor with >= MIN_CELLS cells; a multi-organ donor has lung + >= 2 other organs.
"""
from pathlib import Path
import pandas as pd

MIN_CELLS = 50
ROOT = Path(__file__).resolve().parents[3]
DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUT = ROOT / "exploratory/lung_local_input/output/l3_inventory"
LAB = ROOT / "exploratory/celltype_organ_atlas/output"

ds = pd.read_csv(DATA / "atlas_inventory/census_datasets.csv", usecols=["dataset_id", "collection_id", "collection_name"])
ds["source"] = "census_" + ds.collection_name.str.slice(0, 40).str.replace(r"\W+", "_", regex=True).str.strip("_")
coll = ds.drop_duplicates("dataset_id").set_index("dataset_id")


def tidy_census():
    g = pd.read_parquet(DATA / "atlas_inventory/census_normal_primary_grouped.parquet")
    g = g.join(coll[["collection_id", "source"]], on="dataset_id")
    return g.rename(columns={"tissue_general": "organ", "cell_type": "fine_type"})[
        ["source", "collection_id", "donor_id", "organ", "fine_type", "development_stage", "n"]]


def tidy_a429a442():
    parts = []
    for sub, org in (("a429_celltype_map", None), ("a442_celltype_map", None)):
        c = pd.read_parquet(DATA / "cells" / sub / "cells.parquet",
                            columns=["dataset_id", "donor_id", "organ", "fine_type", "development_stage"])
        parts.append(c.groupby(["dataset_id", "donor_id", "organ", "fine_type", "development_stage"],
                               observed=True).size().rename("n").reset_index())
    c = pd.concat(parts)
    c["collection_id"] = c.dataset_id.map(coll.collection_id)
    c["source"] = "a429a442"
    c["organ"] = c.organ.str.replace("_", " ")
    return c[["source", "collection_id", "donor_id", "organ", "fine_type", "development_stage", "n"]]


def main():
    t = pd.concat([tidy_census(), tidy_a429a442()], ignore_index=True)
    t["organ"] = t.organ.astype(str)
    key = ["source", "collection_id", "donor_id"]
    org = t.groupby(key + ["organ"], observed=True).n.sum().reset_index()
    org = org[org.n >= MIN_CELLS]
    dn = org.groupby(key).apply(lambda d: pd.Series({
        "organs": ";".join(f"{o}:{n}" for o, n in zip(d.organ, d.n)),
        "n_organs": len(d), "has_lung": "lung" in set(d.organ)}), include_groups=False).reset_index()
    stage = t.groupby(key).development_stage.agg(lambda s: ";".join(sorted(set(map(str, s)))[:2])).rename("stage").reset_index()
    dn = dn.merge(stage, on=key)
    dn["multi"] = dn.has_lung & (dn.n_organs >= 3)
    # keep collections with at least one lung donor
    keepc = dn[dn.has_lung].groupby(["source", "collection_id"]).size().index
    dn = dn.set_index(["source", "collection_id"]).loc[keepc].reset_index()
    dn["collection_name"] = dn.collection_id.map(ds.drop_duplicates("collection_id").set_index("collection_id").collection_name)
    dn.drop(columns="multi").to_csv(OUT / "donors.csv", index=False)

    multi = dn[dn.multi][key]
    tt = t.merge(multi, on=key)
    tt = tt.groupby(key + ["organ", "fine_type"], observed=True).n.sum().reset_index()
    tt = tt[tt.n >= MIN_CELLS]
    ty = tt.groupby(["source", "collection_id", "organ", "fine_type"]).size().rename("n_multiorgan_donors_ge50").reset_index()
    labs = pd.concat([pd.read_csv(LAB / "a429_labels.csv"), pd.read_csv(LAB / "a442/a442_labels.csv")])
    labs = labs[["organ", "fine_type", "family", "role"]].drop_duplicates(["organ", "fine_type"])
    labs["organ"] = labs.organ.str.replace("_", " ")
    ty = ty.merge(labs, on=["organ", "fine_type"], how="left")
    ty.loc[~ty.source.eq("a429a442"), ["family", "role"]] = None
    ty.sort_values(["source", "organ", "n_multiorgan_donors_ge50"], ascending=[True, True, False]).to_csv(OUT / "types.csv", index=False)

    # console summary
    for (s, c), d in dn[dn.multi].groupby(["source", "collection_id"]):
        m = ty[(ty.source == s) & (ty.collection_id == c)]
        orgs = {o for r in d.organs for o in (x.split(":")[0] for x in r.split(";"))}
        print(f"{s} [{c[:8]}] multi-organ donors {len(d)}; organs {sorted(orgs)}; "
              f"lung types >=8 donors: {((m.organ=='lung')&(m.n_multiorgan_donors_ge50>=8)).sum()}; "
              f"other-organ types >=8 donors: {((m.organ!='lung')&(m.n_multiorgan_donors_ge50>=8)).sum()}; "
              f"max n per type: {m.n_multiorgan_donors_ge50.max()}")


if __name__ == "__main__":
    main()
