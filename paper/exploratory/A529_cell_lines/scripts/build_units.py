"""A529 stage 0: DepMap 24Q2 default RNA profiles -> one count frame per lineage in the A441 unit format
(donor = ModelID, compartment, stratum = library type, depth = sum of expected counts over all genes, one column per gene symbol).
Counts and metadata only: no clock-gene statistic is computed here.  Run with `python -I`."""
from pathlib import Path
import pandas as pd

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/depmap_24q2")
OUT = Path(__file__).resolve().parents[1] / "output" / "units"
OUT.mkdir(parents=True, exist_ok=True)

model = pd.read_csv(D / "Model.csv", usecols=["ModelID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype",
                                              "GrowthPattern", "OnboardedMedia", "PrimaryOrMetastasis", "SourceType"])
prof = pd.read_csv(D / "OmicsProfiles.csv")
dflt = pd.read_csv(D / "OmicsDefaultModelProfiles.csv")
dflt = dflt[dflt.ProfileType == "rna"].merge(prof[["ProfileID", "Stranded"]], on="ProfileID", how="left")
X = pd.read_csv(D / "OmicsExpressionGenesExpectedCountProfile.csv", index_col=0)
X.columns = [c.split(" (")[0] for c in X.columns]
X = X.loc[:, ~X.columns.duplicated()]
dflt = dflt[dflt.ProfileID.isin(X.index)].drop_duplicates("ModelID")
meta = dflt.merge(model, on="ModelID", how="left")
meta["stratum"] = meta.Stranded.map({True: "stranded", False: "unstranded"}).fillna("unstranded")
meta["depth"] = X.loc[meta.ProfileID, :].sum(axis=1).to_numpy()
meta.to_csv(OUT / "models.csv", index=False)
cnt = meta.groupby("OncotreeLineage").size().rename("n").to_frame()
cnt["n_stranded"] = meta[meta.stratum == "stranded"].groupby("OncotreeLineage").size()
cnt["median_depth_M"] = meta.groupby("OncotreeLineage").depth.median() / 1e6
cnt.fillna(0).sort_values("n", ascending=False).to_csv(OUT / "lineage_counts.csv")
for lin, m in meta.groupby("OncotreeLineage"):
    G = X.loc[m.ProfileID].copy()
    G.insert(0, "depth", m.depth.to_numpy())
    G.insert(0, "stratum", m.stratum.to_numpy())
    G.insert(0, "compartment", "cell_line")
    G.insert(0, "donor", m.ModelID.to_numpy())
    G.reset_index(drop=True).to_parquet(OUT / f"{lin.replace('/', '_').replace(' ', '_')}.parquet")
print(cnt.fillna(0).sort_values("n", ascending=False).to_string())
