"""Bundle: asthma, nasal brushings of children, GSE152004."""
import numpy as np
import bundle as B

n = "asthma_nasal_gse152004"
(m, _), = B.series_matrix(n, "GSE152004").values()
a = m["asthma status"] == "asthmatic"
m = m.assign(person=m.title, tissue="nasal brushing", arm=np.where(a, "case", "control"),
             condition=np.where(a, "asthma", "control"))
B.save(n, B.ncbi_counts(n, "GSE152004"), m, acc="GSE152004", disease_class="airway", kind="counts",
       title="Asthma and healthy children, nasal brushings",
       notes="One sample per child. GEO gives no age, sex, batch or severity (only asthma status). Single study and platform; "
             "recruitment cohort / batch not distinguishable from GEO.")
