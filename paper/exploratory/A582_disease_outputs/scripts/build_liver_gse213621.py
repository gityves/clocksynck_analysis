"""Bundle: liver RNA-seq of controls and NAFLD patients by fibrosis stage group (GSE213621; authors' FPKM matrix, no NCBI counts)."""
import numpy as np, pandas as pd
import bundle as B

n = "liver_nafld_gse213621"
(m, _), = B.series_matrix(n, "GSE213621").values()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213621/suppl/GSE213621_FPKMs_allsamples.txt.gz")
x = pd.read_csv(f, sep="\t", index_col=0).T.astype(np.float32)
x.columns = B._symbols(x.columns)
x = B._collapse(x, "sum")
sid = m.title.str.replace("human liver sample ", "", regex=False)
x.index = x.index.str.replace("Sample_", "", regex=False)
x = x.loc[~x.index.duplicated()]
x = x.rename(index=dict(zip(sid, m.index)))
stage = m["fibrotic stage"].map({"Control": np.nan, "F0F1": 0.5, "F2": 2, "F3F4": 3.5})
m = m.assign(person=sid, tissue="liver", arm=np.where(m["fibrotic stage"] == "Control", "control", "case"),
             condition=np.where(m["fibrotic stage"] == "Control", "control", "NAFLD"), severity=stage, fibrosis_group=m["fibrotic stage"])
B.save(n, x, m, acc="GSE213621", disease_class="liver", kind="tpm",
       title="Human liver RNA-seq, controls and NAFLD by fibrosis group (F0-1, F2, F3-4)",
       notes="Authors' FPKM matrix (values ~1e3 for housekeeping genes: scale not verified; treat as relative). Severity = midpoint of grouped fibrosis stage "
             "(F0F1 0.5, F2 2, F3F4 3.5), NaN for controls; fibrosis_group kept. Each sample its own person (sample id only). No age/sex/batch in GEO; "
             "origin of controls (e.g. donors vs biopsies) not stated. GEO processing text says mm10 but data are human (gene symbols are human).")
