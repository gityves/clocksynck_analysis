"""Bundle: atopic dermatitis skin at weeks 0, 4, 16 of dupilumab or placebo, with healthy skin (GSE130588, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse130588", "GSE130588"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
t = m.tissue
m["person"] = np.where(t.eq("Normal"), "ctrl_" + m["subject id"], m["subject id"])
m["tissue"] = t.map({"LS": "skin lesional", "NL": "skin uninvolved", "Normal": "skin healthy"})
m["arm"] = np.where(t.eq("LS"), "case", "control")
m["condition"] = np.where(t.eq("Normal"), "healthy", "atopic dermatitis")
m["timepoint"] = m.time.map({"Week0": "baseline", "Week4": "week 4", "Week16": "week 16"})
m["treatment"] = m.treatment.map({"Dupilumab": "dupilumab", "Placebo": "placebo", "NA": "none"})
m["severity"] = pd.to_numeric(m.easi, errors="coerce")    # EASI at that visit; SCORAD kept as 'scorad'
m["sex"] = m.sex.replace("NA", np.nan)
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Atopic dermatitis skin before and after dupilumab or placebo, with healthy skin",
       notes="Local copy (sha256 in raw/downloads.json). arm = case for lesional skin, control for the person's own non-lesional skin and for healthy-donor skin "
             "(condition 'healthy'). Severity = EASI at that visit. No response label, age or batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
