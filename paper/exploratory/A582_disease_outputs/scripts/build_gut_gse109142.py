"""Bundle: PROTECT paediatric rectal biopsies, ulcerative colitis against controls (GSE109142)."""
import numpy as np, pandas as pd
import bundle as B

n = "gut_protect_rectum_gse109142"
(m, _), = B.series_matrix(n, "GSE109142").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
uc = m.diagnosis == "Ulcerative Colitis"
m = m.assign(person=m.description.str.extract(r"NIDDK_ID: (\S+)")[0], tissue="rectum", arm=np.where(uc, "case", "control"),
             condition=np.where(uc, "ulcerative colitis", "control"), severity=g("total mayo score"), age=g("age at diagnosis"),
             sex=m.sex.str.lower(), response=m["week 4 remission"].replace("NA", np.nan), pucai=g("pucai"),
             histology_severity=g("histology severity score"), initial_treatment=m["initial treatment"], calprotectin_baseline=m["baseline calprotectin"])
B.save(n, B.ncbi_counts(n, "GSE109142"), m, acc="GSE109142", disease_class="gut", kind="counts",
       title="PROTECT paediatric UC rectal biopsies at diagnosis, Mayo score, remission at week 4",
       notes="Baseline (pre-treatment) rectal biopsy, one per person. 20 controls only: read by severity (total Mayo score; also pucai, histology_severity). "
             "response = week-4 remission (Yes/No). Controls are children without UC recruited in the same study (not stated otherwise). No batch in GEO.")
