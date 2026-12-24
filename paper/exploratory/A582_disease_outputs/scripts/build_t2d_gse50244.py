"""Bundle: human pancreatic islets from organ donors with HbA1c (GSE50244)."""
import numpy as np, pandas as pd
import bundle as B

n = "t2d_islets_gse50244"
(m, _), = B.series_matrix(n, "GSE50244").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
a1c = g("hba1c")
arm = np.where(a1c >= 6.5, "case", np.where(a1c < 5.7, "control", None))
m = m.assign(person="islet_donor_" + m.title.astype(str), tissue="pancreatic islets", arm=pd.Series(arm, index=m.index),
             condition=np.where(a1c >= 6.5, "T2D range (HbA1c>=6.5)", np.where(a1c < 5.7, "normoglycaemic", "intermediate or unknown")),
             severity=a1c, hba1c=a1c, age=g("age"), sex=m.gender.str.lower(), bmi=g("bmi"))
B.save(n, B.ncbi_counts(n, "GSE50244"), m, acc="GSE50244", disease_class="type2diabetes", kind="counts",
       title="Human islets (89 organ donors), HbA1c continuous",
       notes="MARGINAL size: HbA1c is the only metabolic grade (77 donors have it; severity = HbA1c); arm is derived here (case HbA1c>=6.5, control <5.7, "
             "others NaN, GEO gives no diabetes label), so cases are about 10. Isolated islets from organ donors (cultured before extraction, "
             "not sorted). Donor ids are running numbers (one sample per donor). No batch in GEO; islet purity not given.")
