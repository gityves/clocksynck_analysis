"""Bundle: fusiform gyrus, Alzheimer's and controls (GSE95587; RNA-seq), overlapping GSE125583."""
import numpy as np, pandas as pd
import bundle as B

n = "brain_ad_gse95587"
(m, _), = B.series_matrix(n, "GSE95587").values()
braak = m["braak score"].map({"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6})
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person=m["caseid"], tissue="fusiform gyrus", arm=np.where(m.diagnosis == "control", "control", "case"), condition=m.diagnosis,
             age=g("age at death"), sex=m.sex.map({"M": "male", "F": "female"}), severity=braak, braak=m["braak score"], rin=g("rin_score"), pmi=g("post_mortem_interval"))
B.save(n, B.ncbi_counts(n, "GSE95587"), m, acc="GSE95587", disease_class="neurodegeneration", kind="counts",
       title="Fusiform gyrus RNA-seq: Alzheimer's (84) and controls (33), with RIN and PMI",
       notes="GSE125583 (219 AD / 70 controls, same Mayo cohort and case ids '04-45' style) lists samples 'repeated in GSE95587': these donors are part of that series, so "
             "this bundle is a subset (re-sequenced) and must not be pooled with brain_ad_gse125583. Carries RIN and PMI, which GSE125583 lacks.")
