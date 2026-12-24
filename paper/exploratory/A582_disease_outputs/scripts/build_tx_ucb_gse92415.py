"""Bundle: ulcerative colitis colon biopsies before/after golimumab or placebo (GSE92415, PURSUIT)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_ucb_gse92415"
(m, probes), = B.series_matrix(n, "GSE92415").values()
h = m.disease.eq("Healthy")
m["person"] = np.where(h, "ctrl_" + m.title, m.subject)
m["arm"] = np.where(h, "control", "case")
m["condition"] = np.where(h, "healthy", "ulcerative colitis")
m["tissue"] = "colon mucosa"
m["timepoint"] = np.where(h, "baseline", m.visit.str.lower().replace({"week 0": "baseline"}))
m["treatment"] = np.where(h, "none", m.treatment.str.lower())
m["response"] = np.where(h, np.nan, m.wk6response.map({"Yes": "responder", "No": "non-responder"}))
m["severity"] = pd.to_numeric(m["mayo score"], errors="coerce")   # total Mayo score
m["age"] = pd.to_numeric(m.age, errors="coerce")
B.save(n, B.array_matrix(n, "GPL13158", probes), m, acc="GSE92415", disease_class="gut", kind="log2",
       title="Ulcerative colitis colon biopsies before and after golimumab or placebo (PURSUIT)",
       notes="Response = GEO 'wk6response' (clinical response at week 6, PURSUIT definition), copied to all samples of the person. Weeks 0 and 6. "
             "Severity = total Mayo score at each biopsy. Healthy controls (21 samples) have one biopsy and no id in GEO (one id per sample). No sex/batch/clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
both = set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint == "week 6"].person)
print("both:", len(both), c[c.person.isin(both)].drop_duplicates("person").groupby(["treatment", "response"]).size().to_dict())
print(c.groupby("person").size().value_counts().to_dict())
