"""A537 data inventory (metadata only; no clock-gene statistic). Builds the A486 cancer-cell patient set (387) and counts which
covariates exist per cohort. Output: output/inventory/{set387_by_source.csv,meta_columns_by_source.csv,patient_flags.csv}."""
from __future__ import annotations
import glob, os
from pathlib import Path
import anndata
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
OUT = HERE.parents[1] / "output/inventory"
D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
CACHE = EXP / "A486_cell_synchrony/output/cache"
don = pd.read_csv(EXP / "A401_cancer_timekeeping/output/a441/cache/donors.csv")
fr = []
for f in glob.glob(str(CACHE / "half_*.parquet")):
    g = pd.read_parquet(f, columns=["donor", "unit", "half", "n_cells", "depth", "median_umi", "stratum"])
    fr.append(g[g.unit == "cancer"])
g = pd.concat(fr)
n = g.pivot_table(index="donor", columns="half", values="n_cells", aggfunc="sum")
ok = n[(n.A >= 50) & (n.B >= 50)].index
S = don.set_index("donor").loc[ok.intersection(don.donor)]
S = S[S.cancer.isin(S.cancer.value_counts()[lambda s: s >= 10].index)].copy()   # A486: >= 50 cells per half, cancers >= 10 patients
assert len(S) == 387
S["cells_A"], S["cells_B"] = n.A.reindex(S.index), n.B.reindex(S.index)
dep = g.groupby("donor").agg(depth=("depth", "sum"), median_umi=("median_umi", "median"), strata=("stratum", "first"))
S = S.join(dep)
b = pd.read_csv(EXP / "A486_cell_synchrony/output/build/patients.csv")
S["cancer_def"] = b[b.unit == "cancer"].set_index("donor").cancer_def.reindex(S.index)
sp = pd.concat([pd.read_csv(f) for f in glob.glob(str(EXP / "A401_cancer_timekeeping/output/a423/cache/split_*_patients.csv"))]).set_index("donor")
S["cnv_stored"] = sp.clonality_source.reindex(S.index).eq("stored_calls")
S["cnv_n_called_malignant"] = sp.n_called_malignant.reindex(S.index)
S["cnv_n_called_normal"] = sp.n_called_normal.reindex(S.index)
S["n_epi"] = sp.n_epi.reindex(S.index)

# obs columns per source (geo h5ad), patient-level availability
base = {"sample", "patient", "sample_type", "author_cell_type", "sorting", "treatment", "total_umi", "gsm", "gsm_title", "author_cell_type_refined",
        "author_class", "author_cell_subtype", "author_cell_type_l1", "author_cell_type_l3", "author_ncount", "author_cell_type_fine",
        "author_doublet", "author_cellfilt", "author_broad_cell_type", "emulsion", "beads", "n_barcodes_supplied", "library_id"}
rows, flags = [], []
for s, sub in S.groupby("source"):
    f = D / f"geo/{s}/{s}.h5ad"
    if not f.exists():
        kind = "geo_pseudobulk" if (D / f"geo_tumour_a401/{s}").exists() else "scBaseCount_SRX_h5ad" if (D / f"scbc_full/{s}").exists() else "geo_a226_or_other"
        rows.append(dict(source=s, kind=kind, n_patients=len(sub), cancers=",".join(sorted(set(sub.cancer))), extra_obs_columns=""))
        continue
    o = anndata.read_h5ad(f, backed="r").obs
    pid = sub.id.astype(str)
    o = o[o.patient.astype(str).isin(set(pid))]
    extra = [c for c in o.columns if c not in base]
    rows.append(dict(source=s, kind="geo_h5ad", n_patients=len(sub), cancers=",".join(sorted(set(sub.cancer))), extra_obs_columns=";".join(extra)))
    for c in ["treatment", "sample_type", "sorting"] + extra:
        v = o[["patient", c]].copy(); v[c] = v[c].astype(object).map(str)
        v = v[~v[c].isin(["nan", "unknown", "", "None"])]
        per = v.groupby("patient", observed=True)[c].nunique()
        flags.append(dict(source=s, column=c, patients_with_value=int(per.index.isin(pid).sum()), n_patients=len(sub),
                          values=";".join(sorted(map(str, v[c].unique()))[:8])))
pd.DataFrame(rows).to_csv(OUT / "meta_columns_by_source.csv", index=False)
pd.DataFrame(flags).to_csv(OUT / "patient_flags.csv", index=False)
S.reset_index().to_csv(OUT / "set387_patients.csv", index=False)
S.groupby(["cancer", "source"]).agg(n=("cancer", "size"), cells_median=("cells_A", "median"), cnv_stored=("cnv_stored", "sum"),
                                    median_umi=("median_umi", "median")).to_csv(OUT / "set387_by_source.csv")
print(len(S))
