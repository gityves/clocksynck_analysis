"""Bundle: COPD / normal lung tissue, GSE57148 (re-bundled from disk; RNA-seq FPKM, 98 COPD / 91 control)."""
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
import bundle as B
from build_common import record_local

n = "copd_lung_gse57148"
src = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/gse57148/GSE57148_COPD_FPKM_Normalized.txt.gz")
shutil.copy(src, B.raw(n) / src.name)
record_local(n, B.raw(n) / src.name, f"local:{src}")
x = pd.read_csv(src, sep="\t", index_col=0).T
x.index.name = None
x.columns = B._symbols(x.columns)
x = B._collapse(x.astype(np.float32), "sum")
(plat, (m, _)), = B.series_matrix(n, "GSE57148").items()
m = m.assign(sid=m.title.str.extract(r"(\d+-[A-Z]+)\s*$")[0])
m = m[m.sid.isin(x.index)]
x.index = pd.Index(x.index)
x = x.loc[m.sid.values].set_axis(m.index)
case = ~m["disease state"].str.contains("normal|control", case=False)
m = m.assign(person=m.sid, tissue="lung", arm=np.where(case, "case", "control"), condition=np.where(case, "COPD", "control"))
B.save(n, x, m, acc="GSE57148", disease_class="lung_copd", kind="tpm",
       title="COPD and normal lung tissue (LTRC), RNA-seq",
       notes="Authors' normalised FPKM matrix (kind tpm = relative abundance, not counts); local file, series matrix only re-read for sample labels. "
             "No age, sex, smoking, stage or batch in GEO. One sample per person. Controls are normal-lung samples from the same LTRC resource; "
             "arms not known to differ in site but no batch information exists.")
