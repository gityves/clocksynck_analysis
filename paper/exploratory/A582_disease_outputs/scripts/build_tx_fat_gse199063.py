"""Bundle: subcutaneous adipose of women before and 2 and 5 years after gastric bypass, with non-operated controls (GSE199063)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_fat_gse199063", "GSE199063"
(m, probes), = B.series_matrix(n, acc).values()
ctrl = m.time_point.eq("Control")
m["person"] = np.where(ctrl, "ctrl_" + m.subject_id, m.subject_id)
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "non-operated (age-matched)", "obesity")
m["tissue"] = "subcutaneous adipose"
m["timepoint"] = m.time_point.map({"Baseline": "baseline", "2_year": "year 2", "5_year": "year 5", "Control": "baseline"})
m["treatment"] = np.where(ctrl, "none", "Roux-en-Y gastric bypass")
m["sex"] = "F"
B.save(n, B.array_matrix(n, "GPL23126", probes), m, acc=acc, disease_class="adipose", kind="log2",
       title="Subcutaneous adipose of women before and 2 and 5 years after gastric bypass, with non-operated women",
       notes="Control women are non-operated and not necessarily lean ('age-matched nonoperated', see paper). Clariom D array; probe with the highest mean per symbol. "
             "No response, severity (weight/BMI not in GEO), age, batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
for t in ("year 2", "year 5"):
    print("baseline+", t, len(set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint == t].person)))
