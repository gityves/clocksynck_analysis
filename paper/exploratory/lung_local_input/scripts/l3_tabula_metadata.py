"""L3: Tabula Sapiens (v2, CELLxGENE collection e5f58829, metadata json read from <metadata_dir>) donor x organ x cell-type counts from Census obs.

Metadata only (obs columns + var names); no expression matrix is read. Needs cellxgene_census (not in the sccc env;
run in a throwaway venv). Usage: python l3_tabula_metadata.py <metadata_dir> <output_dir>
"""
import sys
import cellxgene_census
import pandas as pd

meta, out = sys.argv[1], sys.argv[2]
import json
# organ-level datasets only: the All/Immune/Stromal/Endothelium/Epithelium/Germline objects re-package the same cells
SKIP = ("All Cells", "Immune", "Stromal", "Endothelium", "Epithelium", "Germline")
coll = json.load(open(f"{meta}/cellxgene_collection_e5f58829.json"))
IDS = [d["dataset_id"] for d in coll["datasets"] if not any(d["title"].endswith(k) for k in SKIP)]
CLOCK = ["ARNTL", "CLOCK", "NPAS2", "NR1D1", "NR1D2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "DBP", "TEF",
         "BHLHE40", "BHLHE41"]
with cellxgene_census.open_soma(census_version="stable") as c:
    print("census", c["census_info"]["summary"].read().concat().to_pandas().query("label=='census_build_date'"))
    obs = (c["census_data"]["homo_sapiens"].obs.read(
        value_filter="dataset_id in " + str(IDS),
        column_names=["soma_joinid", "dataset_id", "donor_id", "tissue", "tissue_general", "cell_type", "sex",
                      "development_stage", "disease", "assay", "suspension_type"]).concat().to_pandas())
    var = c["census_data"]["homo_sapiens"].ms["RNA"].var.read(column_names=["feature_name", "feature_id"]).concat().to_pandas()
obs = obs.astype({c: str for c in obs.columns if str(obs[c].dtype) == "category"})
obs.to_csv(f"{meta}/census_obs_primary_ts.csv.gz", index=False)
print(len(obs), obs.donor_id.nunique())
present = var[var.feature_name.isin(CLOCK)].feature_name.tolist()
print("clock genes in Census var:", len(present), "missing:", sorted(set(CLOCK) - set(present)))

obs["organ"] = obs.tissue_general
dt = obs.groupby(["donor_id", "organ"]).size().unstack(fill_value=0)
don = obs.groupby("donor_id").agg(sex=("sex", "first"), age=("development_stage", "first"))
lung = dt.get("lung", pd.Series(0, index=dt.index)) > 0
rows = []
for d in dt.index:
    org = dt.loc[d][dt.loc[d] > 0]
    rows.append(dict(donor_id=d, sex=don.sex[d], age=don.age[d], has_lung=bool(lung[d]), n_organs=len(org),
                     n_other=len(org) - int(lung[d]), organs=";".join(org.index),
                     cells_per_organ=";".join(f"{k}:{v}" for k, v in org.items())))
dd = pd.DataFrame(rows)
# portal donor table (Donor Network West summaries): age, sex, BMI, downtime, cause of death, KDPI; no donation type given
import html, re
page = open(f"{meta}/donorsummary_portal.html", errors="ignore").read()
tab = []
for r in re.findall(r'<div class="Table-module_row__\w+">(.*?)</div></div>', page, flags=re.S):
    tab.append([html.unescape(re.sub("<[^>]+>", "", x)) for x in re.findall(r'<div class="Table-module_cell[^>]*>(.*?)</div>', r + "</div>", flags=re.S)])
cols = ["donor", "donor_id", "age_y", "sex_portal", "ethnicity", "race", "bmi", "downtime_min", "cause_of_death", "tobacco",
        "alcohol", "iv_drug", "diabetes", "cancer", "hypertension", "cad", "other_conditions", "kdpi"]
pt = pd.DataFrame(tab, columns=cols).drop(columns=["donor"])
pt.to_csv(f"{meta}/donor_table_portal.csv", index=False)
dd = dd.merge(pt[["donor_id", "age_y", "sex_portal", "downtime_min", "cause_of_death", "kdpi"]], on="donor_id", how="left")
rows = dd.to_dict("records")
dd.to_csv(f"{out}/donors.csv", index=False)

sel = [r["donor_id"] for r in rows if r["has_lung"] and r["n_other"] >= 2]
o = obs[obs.donor_id.isin(sel)]
ct = o.groupby(["organ", "cell_type", "donor_id"]).size().reset_index(name="n")
ct = ct[ct.n >= 50]
ty = ct.groupby(["organ", "cell_type"]).donor_id.nunique().reset_index(name="n_donors_ge50")
ty["in_lung"] = ty.organ == "lung"
ty.sort_values(["organ", "n_donors_ge50"], ascending=[True, False]).to_csv(f"{out}/types.csv", index=False)
# types by name across lung vs other organs
lt = set(ty[ty.in_lung & (ty.n_donors_ge50 >= 8)].cell_type)
ot = set(ty[~ty.in_lung & (ty.n_donors_ge50 >= 8)].cell_type)
print("donors lung+>=2 other:", len(sel))
print("lung types >=8 donors:", len(lt), "; other-organ (organ,type) >=8 donors:",
      int(((~ty.in_lung) & (ty.n_donors_ge50 >= 8)).sum()), "; distinct names:", len(ot), "; shared name:", len(lt & ot))
