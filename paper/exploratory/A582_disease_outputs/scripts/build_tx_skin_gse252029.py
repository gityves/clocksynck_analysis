"""Bundle: psoriasis skin at weeks 0, 4, 24, 48 of guselkumab or adalimumab (GSE252029, VOYAGE 1 substudy, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse252029", "GSE252029"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
ls = m.skin.eq("LS")
m["person"] = m["subject id"]
m["tissue"] = np.where(ls, "skin lesional", "skin uninvolved")
m["arm"] = np.where(ls, "case", "control")
m["condition"] = "psoriasis"
m["timepoint"] = m["time point"].map({"WK_0": "baseline", "WK_4": "week 4", "WK_24": "week 24", "WK_48": "week 48"})
m["treatment"] = m.treatment.str.lower()
B.save(n, B.array_matrix(n, "GPL13158", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Psoriasis skin before and after guselkumab or adalimumab (VOYAGE 1 substudy)",
       notes="Local copy (sha256 in raw/downloads.json). 'placebo to guselkumab' = placebo until week 16, then guselkumab: its week-24/48 samples are on guselkumab. "
             "arm = control for own non-lesional skin. No severity, response, age, sex or batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
