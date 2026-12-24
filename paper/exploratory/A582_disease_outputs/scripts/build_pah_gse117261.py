"""Bundle: pulmonary arterial hypertension and failed-donor lungs, GSE117261 (PHBI, Affymetrix Gene ST)."""
import numpy as np
import bundle as B

n = "pah_lung_gse117261"
(plat, (m, x)), = B.series_matrix(n, "GSE117261").items()
ctl = m.clinical_group == "FD"
m = m.assign(person=m.title, tissue="lung", arm=np.where(ctl, "control", "case"),
             condition=np.where(ctl, "control (failed donor)", "PAH " + m.pah_subtype), sex=m.sex.str.lower())
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE117261", disease_class="lung_pah", kind="log2",
       title="Pulmonary arterial hypertension and failed-donor lungs (PHBI)",
       notes="Controls are failed-donor lungs (donor brain death / ICU, procurement), cases are explanted PAH lungs at transplant: tissue source "
             "differs between arms. No age or batch in GEO. 25 controls, 58 PAH (IPAH 32, APAH 17, FPAH 5, other 4). One sample per person.")
