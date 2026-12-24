"""Bundle: six brain regions, laser-captured neurons, Alzheimer's and controls (GSE5281; Affymetrix U133 Plus 2)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "brain_ad_gse5281"
(m, x), = B.series_matrix(n, "GSE5281").values()
st = m["disease state"]
reg = m["organ region"].str.replace("Singulate", "cingulate", regex=False).str.lower().str.replace("posterior cingulate", "posterior cingulate cortex")
m = m.assign(person=m.title, tissue=reg, arm=np.where(st == "normal", "control", "case"), condition=st.replace({"normal": "control"}),
             age=pd.to_numeric(m.age.str.extract(r"(\d+)")[0], errors="coerce"), sex=m.sex, apoe_note=m["genetic variation"], cell_type=m["cell type"],
             batch=m["data_processing"].replace("", np.nan))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE5281", disease_class="neurodegeneration", kind="log2",
       title="Six regions of AD and control brains, laser-captured neurons",
       notes="LASER-CAPTURED NEURONS (layer III / pyramidal neurons), not bulk tissue; per-sample labels like 'EC control 1' carry no donor id, so every sample is its own person "
             "although the regions come from the same donor set (cannot be linked). batch = MAS5 processing label (two submission batches, 2006 / 2007, with different "
             "RNA amounts 10 ng / 10 ug; check against arm). No PMI, pH, RIN or ApoE in GEO.")
