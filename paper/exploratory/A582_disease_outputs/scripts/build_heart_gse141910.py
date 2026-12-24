"""Bundle: heart failure (DCM, HCM, PPCM) and non-failing donor left ventricle, GSE141910 (MAGNet)."""
import numpy as np
import pandas as pd
import bundle as B

n = "heart_failure_gse141910"
(plat, (m, _)), = B.series_matrix(n, "GSE141910").items()
ctl = m.etiology == "Non-Failing Donor"
m = m.assign(person=m.title, tissue="left ventricle", arm=np.where(ctl, "control", "case"),
             condition=m.etiology.replace({"Non-Failing Donor": "control", "Dilated cardiomyopathy (DCM)": "DCM",
                                           "Hypertrophic cardiomyopathy (HCM)": "HCM", "Peripartum cardiomyopathy (PPCM)": "PPCM"}),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.sex.str.lower(), batch=m.title.str[0])
B.save(n, B.ncbi_counts(n, "GSE141910"), m, acc="GSE141910", disease_class="heart", kind="counts",
       title="Heart failure and non-failing donor left ventricles (MAGNet)",
       notes="Source confound: cases are explanted failing hearts at transplant, controls are non-failing donor hearts (brain-dead donors "
             "unsuitable for transplant), by design. batch = first letter of sample id (C / P, centre code not documented in GEO); check its "
             "crosstab with arm: controls 144 P / 17 C, cases 93 P / 102 C (centre confounded with arm). One sample per person. No severity grade.")
