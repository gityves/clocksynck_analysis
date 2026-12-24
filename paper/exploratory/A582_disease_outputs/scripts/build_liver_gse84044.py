"""Bundle: chronic hepatitis B liver biopsies graded by Scheuer fibrosis (GSE84044; Affymetrix U133 Plus 2)."""
import numpy as np, pandas as pd
import bundle as B

n = "liver_hbv_gse84044"
(m, x), = B.series_matrix(n, "GSE84044").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person=m.title, tissue="liver", arm="case", condition="chronic hepatitis B", severity=g("scheuer score s"),
             inflammation_g=g("scheuer score g"), age=g("age"), sex=m.gender.str.lower(), batch=m.batch)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE84044", disease_class="liver", kind="log2",
       title="Chronic hepatitis B liver biopsies by Scheuer fibrosis (S) and inflammation (G) score",
       notes="All persons are HBV cases (no healthy controls): read by severity = Scheuer S (0-4); inflammation_g = Scheuer G. Each sample its own person "
             "(no donor id; check titles). batch from GEO (1-4; 4 batches of unequal size, may track severity).")
