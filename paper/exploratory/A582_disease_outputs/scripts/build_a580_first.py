"""Bundle: MASLD liver biopsies, GSE135251 (206 patients across fibrosis stages, 10 controls)."""
import numpy as np
import bundle as B

n = "liver_masld_gse135251"
(m, _), = B.series_matrix(n, "GSE135251").values()
stage = m["fibrosis stage"].astype(float)
m = m.assign(person=m.title, tissue="liver", arm=np.where(m.disease == "Control", "control", "case"),
             condition=m["group in paper"], severity=stage)
B.save(n, B.ncbi_counts(n, "GSE135251"), m, acc="GSE135251", disease_class="liver", kind="counts",
       title="MASLD liver biopsies by histological stage", notes="10 controls only: read by severity (fibrosis stage)")
