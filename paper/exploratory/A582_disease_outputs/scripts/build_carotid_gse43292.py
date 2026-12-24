"""Bundle: carotid atheroma plaque against intact carotid tissue of the same patient, GSE43292 (32 patients, paired)."""
import numpy as np
import bundle as B

n = "carotid_atheroma_gse43292"
(plat, (m, x)), = B.series_matrix(n, "GSE43292").items()
pl = m.tissue == "Atheroma plaque"
m = m.assign(person="patient" + m.patient, tissue=np.where(pl, "carotid atheroma plaque", "carotid intact tissue"),
             arm=np.where(pl, "case", "control"), condition=np.where(pl, "atheroma", "intact (same patient)"))
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE43292", disease_class="vessel", kind="log2",
       title="Carotid atheroma plaque and adjacent intact tissue (paired)",
       notes="paired: each of 32 patients contributes intact tissue (control) and plaque (case) under the same person id. No age, sex or batch in "
             "GEO. Both arms from the same endarterectomy, same platform.")
