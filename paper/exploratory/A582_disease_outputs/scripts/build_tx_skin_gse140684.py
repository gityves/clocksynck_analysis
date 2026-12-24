"""Bundle: atopic dermatitis skin at weeks 0, 4, 16... of ustekinumab or placebo (GSE140684, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse140684", "GSE140684"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
ls = m.tissue_type.eq("LS")
m["person"] = "S" + m.subject_id
m["tissue"] = np.where(ls, "skin lesional", "skin uninvolved")
m["arm"] = np.where(ls, "case", "control")
m["condition"] = "atopic dermatitis"
m["timepoint"] = m.timepoint.str.replace("W0", "baseline").str.replace("W", "week ")
m["treatment"] = m.treatment.str.lower()
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Atopic dermatitis skin before and after ustekinumab or placebo",
       notes="Local copy (sha256 in raw/downloads.json). arm = control for own non-lesional skin (baseline only). Weeks 4, 16, 20, 32 are not sampled for everyone. "
             "No severity, response, age, sex or batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
