"""Bundle: kidney tubulointerstitium RNA-seq, IgA nephropathy and other CKD against controls (GSE175759)."""
import numpy as np, pandas as pd
import bundle as B

n = "kidney_tubint_gse175759"
(m, _), = B.series_matrix(n, "GSE175759").values()
egfr = pd.to_numeric(m["estimated gfr (ckd-epi)"], errors="coerce")
m = m.assign(person=m.index, tissue="tubulointerstitium", arm=np.where(m.diagnosis == "Control", "control", "case"),
             condition=m.diagnosis, severity=-egfr, egfr=egfr, technical_outlier=m["technical outlier"])
B.save(n, B.ncbi_counts(n, "GSE175759"), m, acc="GSE175759", disease_class="kidney", kind="counts",
       title="Kidney tubulointerstitium RNA-seq: IgAN and CKD with eGFR",
       notes="Each sample its own person (no donor id in GEO). 22 controls only: read by severity = -eGFR (CKD-EPI; higher = worse); "
             "3 samples flagged technical outlier by authors (kept, column technical_outlier). No age/sex/batch in GEO.")
