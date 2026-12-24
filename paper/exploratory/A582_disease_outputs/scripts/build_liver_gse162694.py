"""Bundle: NAFLD/NASH liver biopsies against normal histology (GSE162694)."""
import numpy as np, pandas as pd
import bundle as B

n = "liver_nafld_gse162694"
(m, _), = B.series_matrix(n, "GSE162694").values()
stage = pd.to_numeric(m["fibrosis stage"], errors="coerce")
normal = m["fibrosis stage"] == "normal liver histology"
m = m.assign(person=m.title.str.split().str[-1], tissue="liver", arm=np.where(normal, "control", "case"),
             condition=np.where(normal, "normal histology", "NAFLD/NASH"), severity=stage,
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.sex.str.lower(),
             nas_score=pd.to_numeric(m["nas score"], errors="coerce"))
B.save(n, B.ncbi_counts(n, "GSE162694"), m, acc="GSE162694", disease_class="liver", kind="counts",
       title="NAFLD/NASH liver biopsies by fibrosis stage and NAS, with normal-histology controls",
       notes="One biopsy per person. Controls (normal liver histology) have severity NaN; cases carry fibrosis stage 0-4 and nas_score. "
             "No batch/centre in GEO; whether controls were sampled differently (e.g. surgical vs biopsy) is not stated.")
