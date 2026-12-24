"""Bundle: human islets, non-diabetic, IFG/IGT, T2D and pancreatogenic diabetes (GSE164416)."""
import numpy as np, pandas as pd
import bundle as B

n = "t2d_islets_gse164416"
(m, _), = B.series_matrix(n, "GSE164416").values()
st = m["diabetes status"]
sev = st.map({"ND": 0, "IFG": 1, "IGT": 1, "T2D": 2})
m = m.assign(person=m.title.str.extract(r"Islets_(\w+?)_")[0], tissue="pancreatic islets", arm=np.where(st == "ND", "control", "case"),
             condition=st, severity=sev, batch=m["library_prep_date"], in_filtered_subset=m["in_ins_filtered_data_subset"])
B.save(n, B.ncbi_counts(n, "GSE164416"), m, acc="GSE164416", disease_class="type2diabetes", kind="counts",
       title="Human islets by glycaemic status (ND, IFG, IGT, T2D, T3cD)",
       notes="18 ND controls only (below 25); severity is ordinal glycaemic status (ND 0, IFG/IGT 1, T2D 2; T3cD pancreatogenic diabetes NaN), "
             "so it fits the rule only through that ordinal grade. Isolated islets from pancreatectomy/organ donors (not stated per sample; T3cD "
             "and many ND likely surgical), cultured before extraction. batch = library prep date (six dates); status is unbalanced across dates "
             "(check). No age/sex in GEO.")
