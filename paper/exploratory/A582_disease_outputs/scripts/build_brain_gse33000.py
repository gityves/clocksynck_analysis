"""Bundle: prefrontal cortex, Alzheimer's, Huntington's and non-demented (GSE33000; two-colour log ratios)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "brain_pfc_gse33000"
(m, x), = B.series_matrix(n, "GSE33000").values()
st = m["disease status"]
m = m.assign(person=m.title, tissue="prefrontal cortex (DLPFC)", arm=np.where(st == "non-demented", "control", "case"), condition=st,
             age=pd.to_numeric(m.age.str.extract(r"(\d+\.?\d*)")[0], errors="coerce"), sex=m.gender)
B.save(n, C.ratio_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE33000", disease_class="neurodegeneration", kind="log2",
       title="Prefrontal cortex: Alzheimer's (310), Huntington's (157), non-demented (157)",
       notes="TWO-COLOUR ARRAYS: log ratios against a pool as deposited, NOT logged again; mean level meaningless, no absolute intensity in the series, no level.csv. "
             "Each sample its own person: ids PFC_n are running numbers and cannot be linked to GSE44772 donors even though both come from the same brain "
             "bank (overlap likely, unverifiable). No batch, PMI or Braak in GEO.")
