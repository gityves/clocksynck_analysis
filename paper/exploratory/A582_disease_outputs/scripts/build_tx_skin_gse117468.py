"""Bundle: psoriasis lesional / non-lesional skin at baseline, weeks 4 and 12 of brodalumab, ustekinumab or placebo (GSE117468, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse117468", "GSE117468"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
les = m.tissue.eq("lesional skin")
m["person"] = m.patientid
m["tissue"] = np.where(les, "skin lesional", "skin uninvolved")
m["arm"] = np.where(les, "case", "control")        # own non-lesional skin = control
m["condition"] = "psoriasis"
m["timepoint"] = m.visit.map({"BL": "baseline", "W4": "week 4", "W12": "week 12"})
m["severity"] = pd.to_numeric(m.pasi, errors="coerce")   # PASI of the person at that visit
m["age"] = pd.to_numeric(m.age, errors="coerce")
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Psoriasis lesional and non-lesional skin before and after brodalumab, ustekinumab or placebo (phase 3)",
       notes="Local copy of the series matrix (sha256 in raw/downloads.json). arm = case for lesional skin, control for the same person's non-lesional skin. "
             "Severity = PASI at that visit (same value for the lesional and non-lesional sample). No response label in GEO (derive from PASI if wanted). "
             "No sex; race, bmi, weight in meta columns. Non-lesional skin is not always sampled at every visit.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
