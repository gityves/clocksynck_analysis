"""Bundle: orbit (anterior orbital fat) and lacrimal gland, thyroid eye disease, normal and other orbital diseases (GSE58331; FFPE, Affymetrix U133 Plus 2)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "thyroid_ted_gse58331"
(m, x), = B.series_matrix(n, "GSE58331").values()
d = m.diagnosis
num = m.description.str.extract(r"^(\d+)")[0]
m = m.assign(person=d.str[:4] + "_" + num, tissue=m.tissue, arm=pd.Series(np.where(d == "TED", "case", np.where(d == "Normal", "control", None)), index=m.index),
             condition=d.replace({"TED": "thyroid eye disease", "Normal": "normal", "NSOI": "non-specific orbital inflammation", "GPA": "granulomatosis with polyangiitis"}),
             sex=m.gender.str.lower(), technical_replicate=m.title.str.contains("Technical replicate").astype(int))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE58331", disease_class="thyroid", kind="log2",
       title="Orbital tissue in thyroid eye disease (Graves orbitopathy), normal, NSOI, sarcoidosis, GPA",
       notes="FFPE biopsies (RNA from deparaffinised sections). Anterior orbit: TED 27 vs normal 22 samples; lacrimal gland: TED 8, normal 7 (too few). case = TED, control = normal, "
             "other diagnoses arm NaN (condition kept; use them for specificity). Some samples are technical replicates (flag; same person). Person = diagnosis + number from "
             "description (inferred). Normal orbit comes from a different collection (autopsy/surgical, not stated). No age/batch in GEO; sex given.")
