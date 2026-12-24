"""Bundle: systemic sclerosis skin biopsies, serial, GSE181549 (113 patients, 295 biopsies; 44 controls; Agilent)."""
import numpy as np
import pandas as pd
import bundle as B

n = "ssc_skin_gse181549"
(plat, (m, x)), = B.series_matrix(n, "GSE181549").items()
ssc = m.condition != "Control"
m = m.assign(person=np.where(ssc, m.subject, m.title), tissue="skin", arm=np.where(ssc, "case", "control"),
             condition=np.where(ssc, "systemic sclerosis " + m["diffuse at baseline sample"].str.lower(), "control"),
             timepoint=pd.to_numeric(m["sample number within subject"], errors="coerce"),
             severity=pd.to_numeric(m["mrss at baseline sample"], errors="coerce"),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.gender.str.lower(), race=m.race,
             disease_duration=pd.to_numeric(m["disease duration"], errors="coerce"))
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE181549", disease_class="skin_autoimmune", kind="log2",
       title="Systemic sclerosis skin biopsies (serial) and healthy controls",
       notes="person = 'subject' (same id over serial biopsies; timepoint = sample number 1-4); each control has its own id (no subject id, one biopsy). "
             "severity = baseline mRSS of the patient, repeated on later biopsies (not the mRSS at that biopsy). Single platform; no batch given. "
             "Age is per biopsy.")
