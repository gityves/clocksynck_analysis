"""Bundle: RISK paediatric rectal biopsies, CD, UC and non-IBD controls (GSE117993)."""
import numpy as np, pandas as pd
import bundle as B

n = "gut_risk_rectum_gse117993"
(m, _), = B.series_matrix(n, "GSE117993").values()
ctl = m.diagnosis == "Control"
m = m.assign(person=m.title, tissue="rectum", arm=np.where(ctl, "control", "case"), condition=m["disease subtype"], montreal_location=m.location)
B.save(n, B.ncbi_counts(n, "GSE117993"), m, acc="GSE117993", disease_class="gut", kind="counts",
       title="RISK paediatric rectal biopsies: ileal CD, colonic CD, UC, not-IBD",
       notes="Each sample its own person (titles are running numbers; the ileal series GSE57945 uses other ids, so no matching to it). "
             "Newly diagnosed children; controls are non-IBD children. No age/sex/batch in GEO (age and sex absent). No severity grade.")
