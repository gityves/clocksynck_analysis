"""Bundle: RISK paediatric ileal biopsies, Crohn's disease, ulcerative colitis and non-IBD controls (GSE57945)."""
import numpy as np, pandas as pd
import bundle as B

n = "gut_risk_ileum_gse57945"
(m, _), = B.series_matrix(n, "GSE57945").values()
d = m.diagnosis.str.upper()
hist = m.histopathology.map({"Normal": 0, "Microscopic inflammation": 1, "Macroscopic inflammation": 2})
m = m.assign(person=m.description, tissue="ileum", arm=np.where(d.str.contains("NOT"), "control", "case"),
             condition=np.where(d.str.contains("NOT"), "not IBD", d), severity=hist, age=pd.to_numeric(m["age at diagnosis"], errors="coerce"),
             sex=m.sex.str.lower(), l2_type=m["l2 type"], deep_ulcer=m["deep ulcer"].str.capitalize())
B.save(n, B.ncbi_counts(n, "GSE57945"), m, acc="GSE57945", disease_class="gut", kind="counts",
       title="RISK paediatric ileal biopsies: CD, UC, not-IBD controls",
       notes="Newly diagnosed children, ileal biopsy, one per person (id CCFA_Risk_NNN from description). severity = histopathology "
             "(normal 0, microscopic 1, macroscopic inflammation 2; NaN for controls/undetermined); deep_ulcer kept. Age = age at diagnosis. "
             "Single protocol/centre network (RISK); no batch in GEO. Controls are symptomatic children without IBD.")
