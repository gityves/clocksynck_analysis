"""Bundle: systemic sclerosis skin biopsies, GSE130955 (48 patients, 58 biopsies after re-biopsies; 33 healthy controls)."""
import numpy as np
import pandas as pd
import bundle as B

n = "ssc_skin_gse130955"
(plat, (m, _)), = B.series_matrix(n, "GSE130955").items()
num = lambda c: pd.to_numeric(m[c], errors="coerce")
ssc = m.diagnosis == "SSc patient"
orig = m["original biopsy for this patient"].replace("", np.nan)
m = m.assign(person=orig.fillna(m.title), tissue="skin", arm=np.where(ssc, "case", "control"),
             condition=np.where(ssc, "systemic sclerosis", "control"), timepoint=num("biopsy number for this subject"),
             severity=num("mrss"), age=num("age"), sex=m["sex (0 = female, 1 = male)"].map({"0": "female", "1": "male"}),
             local_skin_score=num("local skin score"), fvc_pct=num("fvc %predicted"))
B.save(n, B.ncbi_counts(n, "GSE130955"), m, acc="GSE130955", disease_class="skin_autoimmune", kind="counts",
       title="Systemic sclerosis skin biopsies and healthy controls",
       notes="person = original biopsy id for re-biopsies, so later biopsies share the patient's id; timepoint = biopsy number (1-3). "
             "severity = mRSS (modified Rodnan skin score; some missing). No batch in GEO. Controls are healthy volunteer skin biopsies "
             "(site may differ from SSc forearm biopsies; not stated).")
