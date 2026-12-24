"""Bundle: atopic dermatitis skin at weeks 0, 4, 12 of fezakinumab or placebo (GSE99802, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse99802", "GSE99802"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
ls = m.tissue.eq("LS")
m["person"] = m["patient id"]
m["tissue"] = np.where(ls, "skin lesional", "skin uninvolved")
m["arm"] = np.where(ls, "case", "control")
m["condition"] = "atopic dermatitis"
m["timepoint"] = m.week.map({"Wk 0": "baseline", "Wk 4": "week 4", "Wk 12": "week 12"})
m["treatment"] = m.treatment.map({"Drug": "fezakinumab", "Placebo": "placebo"})
m["batch"] = m.batch_date + " " + m.lot
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Atopic dermatitis skin before and after fezakinumab (anti-IL-22) or placebo",
       notes="Local copy (sha256 in raw/downloads.json). 'Drug' = fezakinumab (the series title; dose not given per sample). arm = control for own non-lesional skin. "
             "batch = array batch date + lot. No severity, response, age, sex in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
