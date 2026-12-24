"""Bundle: COPD and control lung tissue, GSE76925 (Illumina HT-12, 111 COPD / 40 controls; FEV1 % predicted given)."""
import numpy as np
import pandas as pd
import bundle as B

n = "copd_lung_gse76925"
(plat, (m, x)), = B.series_matrix(n, "GSE76925").items()
num = lambda c: pd.to_numeric(m[c], errors="coerce")
case = m.copd == "case"
m = m.assign(person="P" + m.id, tissue="lung", arm=np.where(case, "case", "control"), condition=np.where(case, "COPD", "control"),
             age=num("age"), sex=m.sex.map({"F": "female", "M": "male"}), fev1_pp=num("fev1.pp"), fev1_fvc=num("fev1fvc"),
             pack_years=num("packyears"), bmi=num("bmi"), race=m.race, batch=np.nan)
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE76925", disease_class="lung_copd", kind="log2",
       title="COPD and control lung tissue (lung resection)",
       notes="No GOLD grade in GEO; FEV1 % predicted and FEV1/FVC kept as columns (fev1_pp, fev1_fvc) for a severity reading. No batch given. "
             "One sample per person. Controls are smokers / ex-smokers with normal spirometry (pack years given); check pack_years by arm.")
