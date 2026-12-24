"""Bundle: hidradenitis suppurativa lesional and own non-lesional skin, before TNF inhibitor, with normal skin (GSE155176, NCBI counts)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_skin_hs_gse155176", "GSE155176"
(m, _), = B.series_matrix(n, acc).values()
cat = m["treatment category"]
keep = cat.isin(["PRE-TNF-alpha inhibitor", "TNF-alpha inhibitor NAIVE"]) | m["tissue type"].eq("Normal Skin")   # untreated only
m = m[keep].copy()
tt = m["tissue type"]
m["person"] = np.where(tt.eq("Normal Skin"), "normal_" + m.title.str.extract(r"^NL(\d+)")[0], "HS_" + m.title.str.extract(r"^(\d+)_")[0])
m["tissue"] = tt.map({"Lesional": "skin lesional", "Non-lesional": "skin uninvolved", "Normal Skin": "skin healthy"})
m["arm"] = np.where(tt.eq("Lesional"), "case", "control")
m["condition"] = np.where(tt.eq("Normal Skin"), "healthy", "hidradenitis suppurativa")
m["timepoint"] = "baseline"
m["treatment"] = np.where(tt.eq("Normal Skin"), "none", "none yet (before TNF inhibitor)")
m["response"] = m.response.str.lower().map({"yes": "responder", "no": "non-responder", "partial": "partial"})
m["sex"] = m["donor sex"].replace("Unknown", np.nan)
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="skin_inflamed", kind="counts",
       title="Hidradenitis suppurativa skin before TNF-inhibitor, with normal skin",
       notes="Only untreated samples (PRE and TNF-naive) are kept; the 'ON' TNF-inhibitor samples are excluded. response = later response to TNF inhibitor (column response). "
             "Controls = own non-lesional skin (20 persons) and normal-skin donors (16). Cases and normals are one study but batch (1-4) may track arm: see crosstab. No age or clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(pd.crosstab(m.tissue, m.batch).to_string()); print("L and NL:", m.groupby("person").tissue.nunique().eq(2).sum())
