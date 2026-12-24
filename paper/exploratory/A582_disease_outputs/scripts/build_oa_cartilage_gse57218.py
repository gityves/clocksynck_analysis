"""Bundle: knee/hip OA cartilage, preserved and damaged of the same person, plus healthy cartilage, GSE57218 (RAAK)."""
import numpy as np
import pandas as pd
import bundle as B

n = "oa_cartilage_gse57218"
(plat, (m, x)), = B.series_matrix(n, "GSE57218").items()
st = m["disease state"]
m = m.assign(person=m.title.str.extract(r"(RAAK_\d+)")[0], tissue="cartilage " + st.map({"Healthy": "healthy", "Preserved": "preserved", "OA": "damaged"}),
             arm=np.where(st == "OA", "case", "control"),
             condition=st.map({"Healthy": "control (healthy donor)", "Preserved": "preserved (same OA patient)", "OA": "OA damaged"}),
             age=pd.to_numeric(m["age (yrs)"], errors="coerce"), sex=m.sex.str.lower())
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE57218", disease_class="joint", kind="log2",
       title="OA cartilage: damaged vs preserved of one patient, and healthy cartilage",
       notes="paired: 33 OA patients give preserved (control) and damaged (case) cartilage under one person id; 7 healthy donors are extra controls "
             "(different source: not OA joints; confounded with their own persons only). No batch or grade in GEO.")
