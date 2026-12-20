"""A530 stage 0: Cell Model Passports (Wellcome Sanger) RNA-seq profiles generated at Sanger -> one count frame per A529 solid lineage,
in the A529 / A441 unit format (donor = DepMap ModelID, compartment, stratum, depth, one column per gene symbol).

Inputs : $SCCC_DATA/cellmodelpassports/{rnaseq_all_20260323.zip, model_list_20261013.csv} (CC BY-NC-ND 4.0, see PROVENANCE.md)
         A529 `output/units/models.csv` and one A529 frame (gene symbols).
Rules  : only rows with data_source == "Sanger" (Broad-derived profiles dropped; the zip carries two Sanger datasets, 22 and 30);
         counts = htseq_read_count (raw read counts; RSEM expected counts are also written to output/units_rsem/);
         stratum = "sanger_ds<dataset_id>" (the files carry no library / protocol field; the two datasets differ ~4x in depth);
         one profile per model after dedup (highest depth); depth = sum over ALL Sanger genes; columns restricted to the A529 gene symbols.
Counts and metadata only: no clock-gene statistic is computed.   Run with `python -I`.
"""
from pathlib import Path
import gzip
import re
import zipfile

import pandas as pd

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/cellmodelpassports")
A529 = Path(__file__).resolve().parents[2] / "A529_cell_lines" / "output" / "units"
OUT = Path(__file__).resolve().parents[1] / "output"
SOLID = ["Lung", "CNS/Brain", "Skin", "Bowel", "Esophagus/Stomach", "Ovary/Fallopian Tube", "Breast", "Head and Neck", "Soft Tissue",
         "Pancreas", "Kidney", "Bone", "Biliary Tract", "Uterus", "Peripheral Nervous System", "Bladder/Urinary Tract", "Liver", "Pleura", "Cervix"]
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP RORA TEF CIART".split()
MIN_PAIRED = 15
GTF = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/gencode_v29/gencode.v29.basic.annotation.gtf.gz")


def gencode_ensembl() -> dict:
    """GENCODE v29 gene_name -> unversioned Ensembl id (first occurrence); bridges symbols renamed between DepMap and Sanger."""
    out = {}
    with gzip.open(GTF, "rt") as f:
        for ln in f:
            if ln[0] != "#" and ln.split("\t", 3)[2] == "gene":
                a = ln.split("\t")[8]
                out.setdefault(re.search(r'gene_name "([^"]+)"', a).group(1), re.search(r'gene_id "([^.]+)', a).group(1))
    return out


def harmonise(sanger: pd.DataFrame, genes529: list) -> dict:
    """A529 symbol -> Sanger symbol: identical symbol, else the Sanger symbol of the same Ensembl gene (via GENCODE v29 names)."""
    ens = sanger.drop_duplicates("gene_symbol").set_index("ensembl_gene_id").gene_symbol.astype(str).to_dict()
    syms = set(sanger.gene_symbol.astype(str).unique())
    g2e = gencode_ensembl()
    m = {}
    for g in genes529:
        if g in syms:
            m[g] = g
        elif g2e.get(g) in ens:
            m[g] = ens[g2e[g]]
    return m


def sanger_rows() -> pd.DataFrame:
    """Sanger-generated rows of the long rnaseq table (cached as parquet next to the download)."""
    cache = D / "derived" / "sanger_rows.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    out = []
    with zipfile.ZipFile(D / "rnaseq_all_20260323.zip") as z, z.open("rnaseq_all_20260323.csv") as f:
        cols = ["dataset_id", "model_id", "gene_symbol", "ensembl_gene_id", "htseq_read_count", "rsem_expected_count", "data_source", "duplicate"]
        for c in pd.read_csv(f, chunksize=2_000_000, usecols=cols, dtype={"duplicate": str}):
            out.append(c[c.data_source == "Sanger"].drop(columns="data_source"))
    d = pd.concat(out)
    cache.parent.mkdir(exist_ok=True)
    d.to_parquet(cache)
    return d


def main():
    models = pd.read_csv(A529 / "models.csv")
    solid = models[models.OncotreeLineage.isin(SOLID)]
    cmp_ = pd.read_csv(D / "model_list_20261013.csv", usecols=["model_id", "BROAD_ID", "model_name", "model_type", "tissue", "growth_properties"],
                       low_memory=False)
    d = sanger_rows()
    d["model_id"] = d.model_id.astype(str)
    genes529 = [c for c in pd.read_parquet(A529 / "Lung.parquet").columns if c not in ("donor", "compartment", "stratum", "depth")]
    print("Sanger rows", len(d), "datasets", d.dataset_id.value_counts().to_dict())
    print("symbols per profile (rows / unique):", d.groupby(["dataset_id", "model_id"]).gene_symbol.agg(["size", "nunique"]).drop_duplicates().to_dict("records"))

    # profile table: depth over all genes; one per (model) = highest depth
    prof = d.groupby(["dataset_id", "model_id"]).agg(depth_htseq=("htseq_read_count", "sum"), depth_rsem=("rsem_expected_count", "sum")).reset_index()
    n_prof = prof.groupby("model_id").size()
    prof = prof.sort_values("depth_htseq", ascending=False)
    keep = prof.drop_duplicates("model_id").merge(cmp_, on="model_id", how="left")
    keep["n_sanger_profiles"] = keep.model_id.map(n_prof)
    keep["stratum"] = "sanger_ds" + keep.dataset_id.astype(str)
    # link to DepMap through BROAD_ID (ACH-...)
    paired = keep.merge(solid[["ModelID", "CellLineName", "OncotreeLineage", "stratum", "depth"]].rename(
        columns={"ModelID": "BROAD_ID", "stratum": "stratum_broad", "depth": "depth_broad"}), on="BROAD_ID", how="inner")
    OUT.mkdir(exist_ok=True)
    (OUT / "units").mkdir(exist_ok=True)
    (OUT / "units_rsem").mkdir(exist_ok=True)
    paired.to_csv(OUT / "units" / "paired_models.csv", index=False)
    keep.to_csv(OUT / "sanger_profiles_all.csv", index=False)

    # long -> wide for the paired profiles, restricted to A529 symbols
    sel = d.merge(paired[["dataset_id", "model_id"]], on=["dataset_id", "model_id"])
    hm = harmonise(sel, genes529)
    inv_map = {v: k for k, v in hm.items()}   # Sanger symbol -> A529 symbol (first A529 symbol wins)
    print(f"A529 genes {len(genes529)}; matched by symbol {sum(k == v for k, v in hm.items())}; by Ensembl bridge {sum(k != v for k, v in hm.items())}; unmatched {len(genes529) - len(hm)}")
    sel = sel[sel.gene_symbol.astype(str).isin(inv_map)].copy()
    sel["gene_symbol"] = sel.gene_symbol.astype(str).map(inv_map)
    dup = sel.groupby(["model_id", "gene_symbol"]).size().gt(1).sum()
    print("duplicated (model, symbol) pairs among A529 symbols:", dup)
    for col, sub in (("htseq_read_count", "units"), ("rsem_expected_count", "units_rsem")):
        W = sel.groupby(["model_id", "gene_symbol"])[col].sum().unstack()
        W = W.reindex(columns=[g for g in genes529 if g in W.columns])
        for lin, m in paired.groupby("OncotreeLineage"):
            G = W.loc[m.model_id].copy()
            G.insert(0, "depth", m["depth_" + ("htseq" if col.startswith("htseq") else "rsem")].to_numpy())
            G.insert(0, "stratum", m.stratum.to_numpy())
            G.insert(0, "compartment", "cell_line")
            G.insert(0, "donor", m.BROAD_ID.to_numpy())   # DepMap ModelID, as in A529
            G.reset_index(drop=True).to_parquet(OUT / sub / f"{lin.replace('/', '_').replace(' ', '_')}.parquet")
    pres = {g: g in genes529 for g in CLOCK}
    pres_s = {g: g in hm for g in CLOCK}
    pd.Series(hm, name="sanger_symbol").rename_axis("a529_symbol").to_csv(OUT / "gene_map.csv")
    pd.DataFrame({"gene": CLOCK, "in_A529_frame": [pres[g] for g in CLOCK], "in_Sanger_files_after_harmonisation": [pres_s[g] for g in CLOCK],
                  "in_Sanger_unit_frame": [g in W.columns for g in CLOCK]}).to_csv(OUT / "clock_gene_presence.csv", index=False)

    # inventory
    inv = solid.groupby("OncotreeLineage").size().rename("n_A529").to_frame()
    inv["n_paired"] = paired.groupby("OncotreeLineage").size()
    inv["n_paired_ds22"] = paired[paired.dataset_id == 22].groupby("OncotreeLineage").size()
    inv["n_paired_ds30"] = paired[paired.dataset_id == 30].groupby("OncotreeLineage").size()
    inv = inv.fillna(0).astype(int)
    inv["qualifies_ge15"] = inv.n_paired >= MIN_PAIRED
    inv["median_depth_sanger_M"] = paired.groupby("OncotreeLineage").depth_htseq.median() / 1e6
    inv["median_depth_broad_M"] = paired.groupby("OncotreeLineage").depth_broad.median() / 1e6
    inv.sort_values("n_paired", ascending=False).to_csv(OUT / "paired_inventory.csv")
    print(inv.sort_values("n_paired", ascending=False).to_string())
    print("paired total", len(paired), "| profiles with >1 Sanger profile (all Sanger models):", int((n_prof > 1).sum()),
          "| among paired:", int((paired.n_sanger_profiles > 1).sum()))
    dep = pd.concat([keep.assign(institute="Sanger (htseq)", depth=keep.depth_htseq, group="ds" + keep.dataset_id.astype(str))[["institute", "group", "depth"]],
                     paired.assign(institute="Broad (RSEM, A529)", group=paired.stratum_broad, depth=paired.depth_broad)[["institute", "group", "depth"]]])
    q = dep.groupby(["institute", "group"]).depth.describe(percentiles=[.05, .25, .5, .75, .95]) / 1e6
    q["n"] = dep.groupby(["institute", "group"]).size()
    q.to_csv(OUT / "depth_by_institute.csv")
    print(q.to_string())
    print(paired.groupby("dataset_id").size().to_dict(), "paired by Sanger dataset")


if __name__ == "__main__":
    main()
