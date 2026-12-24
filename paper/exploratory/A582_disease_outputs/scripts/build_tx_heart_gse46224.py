"""Bundle: failing left ventricle apex before and after LVAD, poly-A RNA-seq, with non-failing hearts (GSE46224)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "tx_heart_gse46224", "GSE46224"
(m, _), = B.series_matrix(n, acc).values()
m = m[m.library_selection.eq("cDNA")]                      # poly-A libraries only (the other 40 are small RNA libraries)
x = m.title.str.extract(r"^(NF|ICM|NICM)(\+LVAD)?(\d+)_RNASeq")
nf = x[0].eq("NF")
m["person"] = np.where(nf, "ctrl_" + x[2], x[0] + "_" + x[2])
m["arm"] = np.where(nf, "control", "case")
m["condition"] = m.diagnosis.map({"non-failing": "non-failing", "ischemic cardiomyopathy": "ischemic cardiomyopathy", "non-ischemic cardiomyopathy": "non-ischemic cardiomyopathy"})
m["tissue"] = "left ventricle apex"
m["timepoint"] = np.where(x[1].notna(), "after LVAD", "baseline")
m["treatment"] = np.where(nf, "none", "LVAD")
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="heart", kind="counts",
       title="Failing left ventricle before and after LVAD, poly-A RNA-seq, non-failing hearts",
       notes="Pairing is inferred from the sample numbers (ICMk <-> ICM+LVADk, NICMk <-> NICM+LVADk); GEO does not say they are the same patients, the paper "
             "should be checked before use. Small-RNA libraries of the series are excluded. Time under support not given. No response, age, sex, batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
print("both:", c.groupby("person").timepoint.nunique().eq(2).sum())
