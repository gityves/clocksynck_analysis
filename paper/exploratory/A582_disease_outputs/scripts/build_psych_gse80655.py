"""Bundle: AnCg, DLPFC, nAcc of schizophrenia, bipolar, MDD and control donors (GSE80655; counts, local files)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "psych_3region_gse80655"
P = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/psych_multiregion/GSE80655/"
C.use_local(n, [P + "GSE80655_series_matrix.txt.gz", P + "GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz"])
(m, _), = B.series_matrix(n, "GSE80655").values()
x = pd.read_csv(P + "GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz", sep="\t", index_col=0).T.astype(np.float32)
x = C.ensembl_to_symbol(x)
x.index = x.index.map(dict(zip(m.description, m.index)))
x = x[x.index.notna()]
dx = m["clinical diagnosis"]
m = m.assign(person=m.title.str.split("_").str[0], tissue=m["brain region"], arm=np.where(dx == "Control", "control", "case"), condition=dx,
             age=pd.to_numeric(m["age at death"], errors="coerce"), sex=m.gender.map({"M": "male", "F": "female"}),
             pmi=pd.to_numeric(m["post-mortem interval"], errors="coerce"), ph=pd.to_numeric(m["brain ph"], errors="coerce"), ethnicity=m.ethnicity)
B.save(n, x, m, acc="GSE80655", disease_class="psychiatric", kind="counts",
       title="Three brain regions (AnCg, DLPFC, nAcc) in schizophrenia, bipolar, MDD and controls",
       notes="Authors' updated count matrix (local). Same donor id (X number in titles) over regions where sampled; not every donor in every region (24 per group-region). "
             "Cases are three diagnoses (see condition). Males 79 %; arm sex balance not checked. No batch/RIN in GEO. Death by suicide common in cases, not in controls.")
