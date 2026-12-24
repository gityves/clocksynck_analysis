"""Bundle: heart failure (ischaemic, idiopathic DCM) and non-failing left ventricle, GSE57338."""
import numpy as np
import pandas as pd
import bundle as B

n = "heart_failure_gse57338"
(plat, (m, x)), = B.series_matrix(n, "GSE57338").items()
ctl = m["disease status"] == "non-failing"
m = m.assign(person=m.description, tissue="left ventricle", arm=np.where(ctl, "control", "case"),
             condition=m["disease status"].replace({"non-failing": "control", "ischemic": "ischemic cardiomyopathy",
                                                    "idiopathic dilated CMP": "DCM"}),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.gender)
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE57338", disease_class="heart", kind="log2",
       title="Heart failure and non-failing left ventricle (Affymetrix HuGene 1.1 ST)",
       notes="Source confound: cases are explanted failing hearts, controls non-failing donor hearts. No batch in GEO. One sample per person. "
             "No severity grade.")
