"""Bundle: Harvard brain bank, DLPFC / visual cortex / cerebellum of the same donors, Alzheimer's against non-demented (GSE44772; two-colour log ratios)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "brain_hbtrc_gse44772"
(m, x), = B.series_matrix(n, "GSE44772").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
reg = m.title.str.extract(r"_(\w+)$")[0].map({"CR": "cerebellum", "PFC": "prefrontal cortex (DLPFC)", "VC": "visual cortex"})
m = m.assign(person="donor_" + m.title.str.extract(r"^(\d+)_")[0], tissue=reg, arm=np.where(m.disease == "A", "case", "control"),
             condition=m.disease.map({"A": "Alzheimer's disease", "N": "non-demented"}), age=g("age"), sex=m.gender.map({"M": "male", "F": "female"}),
             batch=m.batch, pmi=g("pmi"), ph=g("ph"), rin=g("rin"), preservation=m.pres)
B.save(n, C.ratio_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE44772", disease_class="neurodegeneration", kind="log2",
       title="Brain bank: three regions of 230 donors, Alzheimer's vs non-demented",
       notes="TWO-COLOUR ARRAYS: values are log10-or-log2 ratios against a regional pool as deposited (Rosetta-processed), NOT logged again; the mean level of a "
             "gene is meaningless (about 0) and no absolute intensity is in the series, so no level.csv. Probes of one symbol averaged. Same donor id over "
             "the three regions (checked: age, sex, disease agree within id; 230 donors, 3 samples each). No Braak stage in GEO (severity NaN; pmi, ph, rin kept). "
             "Batch 1-3 and preservation (LNV vs dry ice) are columns; arm vs batch balance not checked here.")
