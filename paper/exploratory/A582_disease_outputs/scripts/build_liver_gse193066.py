"""Bundle: NAFLD liver biopsies, first and second biopsy of the same patient (GSE193066)."""
import numpy as np, pandas as pd
import bundle as B

n = "liver_nafld_gse193066"
(m, _), = B.series_matrix(n, "GSE193066").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person=m.title.str.replace(r"_[12]$", "", regex=True), tissue="liver", arm="case", condition="NAFLD",
             timepoint=m.biopsy.str[0].astype(int), severity=g("fibrosis stage"), age=g("age"), sex=m.sex,
             nas_score=g("nafld activity score"), batch=m.description)
B.save(n, B.ncbi_counts(n, "GSE193066"), m, acc="GSE193066", disease_class="liver", kind="counts",
       title="NAFLD liver biopsies, paired first and second biopsy",
       notes="All persons NAFLD cases (no controls); 58 of 106 persons have a second biopsy (same person id, timepoint 1/2; person = title without _1/_2, "
             "inferred from titles). Read by severity (fibrosis stage). batch = expression-file label (NAFLD.HUn106 / NASH.HUn164 = first / second "
             "biopsy files), so timepoint is confounded with file. Age is as at the sample (check if constant within person).")
