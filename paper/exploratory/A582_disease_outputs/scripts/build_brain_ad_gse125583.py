"""Bundle: fusiform gyrus, Alzheimer's and controls (GSE125583; RNA-seq)."""
import numpy as np, pandas as pd
import bundle as B

n = "brain_ad_gse125583"
(m, _), = B.series_matrix(n, "GSE125583").values()
braak = m["braak.score"].map({"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6})
rep = m.description.str.extract(r"GSE95587: (GSM\d+)")[0]
m = m.assign(person=m["case id"], tissue="fusiform gyrus", arm=np.where(m.diagnosis == "control", "control", "case"),
             condition=m.diagnosis.replace({"control": "control"}), age=pd.to_numeric(m.age, errors="coerce"), sex=m.sex.map({"M": "male", "F": "female"}),
             severity=braak, braak=m["braak.score"], in_gse95587=rep.notna().astype(int), gse95587_sample=rep)
B.save(n, B.ncbi_counts(n, "GSE125583"), m, acc="GSE125583", disease_class="neurodegeneration", kind="counts",
       title="Fusiform gyrus RNA-seq: Alzheimer's (219) and controls (70), Braak stage",
       notes="Severity = Braak (I-VI as 1-6; controls have it too where given). GEO description says which samples are 'repeated in GSE95587' (column in_gse95587 / "
             "gse95587_sample): same donors/samples in both series (89 of the 117 GSE95587 case ids are in this series), so do not pool them. No PMI, pH, RIN, ApoE or batch in GEO. Mayo Clinic cohort (not Harvard).")
