"""Bundle: atopic dermatitis lesions at days 1, 8, 15 of crisaborole or vehicle, intrapatient randomised (GSE133477, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse133477", "GSE133477"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
nl = m.tissue.eq("NONLESIONAL")
m["person"] = m.patient_id
m["tissue"] = np.where(nl, "skin uninvolved", "skin lesional " + m.treatment.str.lower() + "-lesion")
m["arm"] = np.where(nl, "control", "case")
m["condition"] = "atopic dermatitis"
m["timepoint"] = m.week.map({"DAY1": "baseline", "DAY8": "day 8", "DAY15": "day 15", "ET": "early termination"})
m["treatment"] = np.where(nl, "none", m.treatment.str.lower())
m["batch"] = m.batch_date
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Atopic dermatitis skin before and after crisaborole or vehicle (intrapatient randomised)",
       notes="Local copy (sha256 in raw/downloads.json). Each patient has two lesions, one on crisaborole and one on vehicle, so tissue names the treated lesion "
             "('skin lesional crisaborole-lesion' / '... vehicle-lesion'); the day-1 sample of a lesion is its baseline (labelled with the lesion's assigned treatment). "
             "arm = control for the single non-lesional sample (day 1). 'early termination' samples are 2. No severity, response, age, sex in GEO. "
             "batch = biopsy-processing date.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.arm == "case"]
for t in ("skin lesional crisaborole-lesion", "skin lesional vehicle-lesion"):
    x = l[l.tissue == t]
    print(t, "both:", len(set(x[x.timepoint == "baseline"].person) & set(x[x.timepoint != "baseline"].person)))
