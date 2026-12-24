"""Bundle: failing left ventricle before and after a ventricular assist device (VAD), with non-failing hearts (GSE21610)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_heart_gse21610", "GSE21610"
(m, probes), = B.series_matrix(n, acc).values()
nf = m["vad status"].eq("unsupported")
m["person"] = np.where(nf, "ctrl_" + m.title, "VAD_" + m["sample pairs"])
m["arm"] = np.where(nf, "control", "case")
m["condition"] = np.where(nf, "non-failing", m["disease status"].str.replace(r" \(VD\)", "", regex=True))
m["tissue"] = "left ventricle myocardium"
m["timepoint"] = m["vad status"].map({"before VAD support": "baseline", "after VAD support": "after VAD", "unsupported": "baseline"})
m["treatment"] = np.where(nf, "none", m.vad)
m["age"] = pd.to_numeric(m.age, errors="coerce")
m["sex"] = m.gender.str.upper()
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="heart", kind="log2",
       title="Failing left ventricle before and after VAD support, non-failing controls",
       notes="Pairing from GEO 'sample pairs' (30 pairs); the time under support is not stated in GEO, timepoint = 'after VAD' (days to months of support vary by patient). "
             "Non-failing donor hearts (8) have one sample. The VAD type is the treatment (several devices). No response label or batch in GEO. "
             "Disease: dilated or ischemic cardiomyopathy.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
print("both:", c.groupby("person").timepoint.nunique().eq(2).sum(), c.drop_duplicates("person").condition.value_counts().to_dict())
