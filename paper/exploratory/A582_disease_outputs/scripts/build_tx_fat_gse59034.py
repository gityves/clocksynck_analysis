"""Bundle: subcutaneous adipose tissue of obese women before and after bariatric surgery, and never-obese controls (GSE59034)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_fat_gse59034"
(m, probes), = B.series_matrix(n, "GSE59034").values()
rep = m.title.str.extract(r"rep(\d+)")[0]
ctrl = m.title.str.contains("never-obese")
m["person"] = np.where(ctrl, "ctrl_" + rep, "P" + rep)
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "never-obese", "severe obesity")
m["tissue"] = "subcutaneous adipose"
m["timepoint"] = np.where(m.title.str.contains("after"), "post-surgery", "baseline")
m["treatment"] = np.where(ctrl, "none", "bariatric surgery")
m["sex"] = "F"
B.save(n, B.array_matrix(n, "GPL11532", probes), m, acc="GSE59034", disease_class="adipose", kind="log2",
       title="Subcutaneous adipose of obese women before and after bariatric surgery, never-obese controls",
       notes="Pairing is inferred from the 'repN' number in the titles (GEO has no explicit id; the design states obese before n=16 and after n=16): "
             "before/after repN taken as one woman, controls as separate women. Time after surgery is not stated in GEO. No response, age, batch, clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
print("both:", len(set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint != "baseline"].person)))
