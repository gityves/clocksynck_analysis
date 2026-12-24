"""Bundle: NAFLD liver biopsies with histological grades (GSE130970); no controls."""
import numpy as np, pandas as pd
import bundle as B

n = "liver_nafld_gse130970"
(m, _), = B.series_matrix(n, "GSE130970").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person=m.title, tissue="liver", arm="case", condition="NAFLD", severity=g("fibrosis stage"),
             age=g("age at biopsy"), sex=m.sex.map({"F": "female", "M": "male"}), nas_score=g("nafld activity score"),
             steatosis=g("steatosis grade"), ballooning=g("cytological ballooning grade"), inflammation=g("lobular inflammation grade"))
B.save(n, B.ncbi_counts(n, "GSE130970"), m, acc="GSE130970", disease_class="liver", kind="counts",
       title="NAFLD liver biopsies with fibrosis stage and NAS components",
       notes="All persons are NAFLD cases (no healthy controls): read by severity (fibrosis stage 0-4; nas_score, steatosis, ballooning, inflammation kept). "
             "Each sample its own person (no donor id in GEO). No batch in GEO.")
