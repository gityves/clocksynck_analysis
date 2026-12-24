"""Bundle: BA9 prefrontal cortex, Parkinson's disease and controls (GSE68719; mRNA-seq)."""
import numpy as np, pandas as pd
import bundle as B

n = "brain_pd_gse68719"
(m, _), = B.series_matrix(n, "GSE68719").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
pre = m.title.str.extract(r"^([A-Za-z]+)_")[0]
print(pre.value_counts().to_dict())
m = m.assign(person=m.title.str.split(" ").str[0], tissue="prefrontal cortex (BA9)", arm=np.where(pre == "C", "control", "case"),
             condition=pre.map({"C": "control", "PD": "Parkinson's disease", "P": "Parkinson's disease", "HD": "Huntington's disease", "H": "Huntington's disease"}).fillna(pre),
             age=g("age at death"), sex=m.gender, pmi=g("post-mortem interval (pmi)"), rin=g("rna integrity number (rin)"))
B.save(n, B.ncbi_counts(n, "GSE68719"), m, acc="GSE68719", disease_class="neurodegeneration", kind="counts",
       title="Prefrontal cortex BA9: Parkinson's disease and neurologically normal controls",
       notes="One sample per donor (id from title). Control and case from one brain bank (Harvard), no batch in GEO. No severity grade.")
