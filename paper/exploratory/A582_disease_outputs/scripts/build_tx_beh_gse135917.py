"""Bundle: subcutaneous fat in obstructive sleep apnoea before and after CPAP, with normal controls (GSE135917)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_beh_gse135917", "GSE135917"
(m, probes), = B.series_matrix(n, acc).values()
t = m.title
cpap = t.str.contains("CPAP")
num = t.str.extract(r"(\d{4})[bc]$")[0]
ctrl = t.str.startswith("Normal")
m["person"] = np.where(cpap, "CPAP_" + num, np.where(ctrl, "ctrl_", "OSA_") + t.str.extract(r"Subject (\d+)-")[0].fillna(""))
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", "obstructive sleep apnoea")
m["tissue"] = "subcutaneous fat"
m["timepoint"] = np.where(t.str.contains("after CPAP"), "after CPAP", "baseline")
m["treatment"] = np.where(cpap, "CPAP", "none")
m["age"] = pd.to_numeric(m.age, errors="coerce")
m["bmi"] = pd.to_numeric(m.bmi, errors="coerce")
B.save(n, B.array_matrix(n, "GPL6244", probes), m, acc=acc, disease_class="sleep", kind="log2",
       title="Subcutaneous fat in obstructive sleep apnoea before and after CPAP",
       notes="Two designs in one series: 24 OSA persons before/after effective CPAP (ids CPAP_NNNN, the four-digit number in the title) and 10 OSA persons (OSA_N) vs 8 "
             "normal controls (ctrl_N), one sample each. Duration of CPAP and clock time of the biopsies are not in GEO. No response label (all CPAP were 'effective' per series "
             "design), severity (AHI not in GEO) or batch.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.treatment == "CPAP"]
print("both:", c.groupby("person").timepoint.nunique().eq(2).sum())
