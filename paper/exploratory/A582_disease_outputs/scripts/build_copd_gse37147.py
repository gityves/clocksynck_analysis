"""Bundle: COPD and non-COPD smokers, bronchial brushings, GSE37147 (Entrez-probe array)."""
import numpy as np
import pandas as pd
import bundle as B
from build_common import array_with_probe_map, entrez_symbols

n = "copd_brush_gse37147"
(plat, (m, x)), = B.series_matrix(n, "GSE37147").items()
num = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m[m.copd.isin(["yes", "no"])]
case = m.copd == "yes"
m = m.assign(person=m["patient number"], tissue="bronchial brushing", arm=np.where(case, "case", "control"),
             condition=np.where(case, "COPD", "control"), age=pd.to_numeric(m["age (years)"], errors="coerce"),
             sex=m.sex.map({"F": "female", "M": "male"}), fev1_pct=pd.to_numeric(m["fev1%"], errors="coerce"),
             fev1_fvc=pd.to_numeric(m["fev1/fvc"], errors="coerce"), smoking=m["smoking status"],
             pack_years=pd.to_numeric(m["pack years"], errors="coerce"), inhaled_meds=m["inhaled medications"],
             asthma_history=m["history of asthma"], batch=m.description.str.extract(r"^AS_COPD_([A-Za-z]+)")[0])
B.save(n, array_with_probe_map(n, plat, x.loc[:, m.index], entrez_symbols(n).reindex(x.index.str.replace('_at', '')).set_axis(x.index)), m, acc="GSE37147", disease_class="lung_copd", kind="log2",
       title="COPD and non-COPD smokers, bronchial brushings",
       notes="Only the 238 samples with a COPD status are kept (31 without status dropped). Controls are smokers/ex-smokers without COPD, so no "
             "never-smokers. No GOLD grade: FEV1 % predicted and FEV1/FVC kept (fev1_pct, fev1_fvc). batch = letter prefix of the sample "
             "description (cohort / run code, not documented in GEO). Check arms against batch and smoking in meta.csv.")
