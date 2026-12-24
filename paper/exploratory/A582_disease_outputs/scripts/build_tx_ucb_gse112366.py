"""Bundle: Crohn's ileum biopsies at weeks 0, 8, 44 of ustekinumab or placebo (GSE112366, UNITI)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_ucb_gse112366"
(m, probes), = B.series_matrix(n, "GSE112366").values()
ctrl = m.diagnosis.str.startswith("Normal")
m["person"] = np.where(ctrl, "ctrl_" + m.subject, m.subject)
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", "Crohn's disease")
m["tissue"] = "ileum mucosa"
m["timepoint"] = np.where(ctrl, "baseline", m.visit.map({"I-WK0": "baseline", "I-WK8": "week 8", "M-WK44": "week 44"}))
ind = m.treatment_induction.map({"Ust": "ustekinumab induction", "Pbo": "placebo induction"})
mnt = m.treatment_maintenance.map({"Ust8W": "ustekinumab q8w", "Ust12W": "ustekinumab q12w", "Pbo": "placebo", "Discontinued": "discontinued", ".": "unknown"})
m["treatment"] = np.where(ctrl, "none", ind.fillna("") + " / " + mnt.fillna(""))
m["response"] = np.where(ctrl, np.nan, m["i-wk8 response"].map({"Y": "responder", "N": "non-responder"}))
m["severity"] = pd.to_numeric(m["ileum ses-cd score"], errors="coerce")   # ileal SES-CD at each biopsy
B.save(n, B.array_matrix(n, "GPL13158", probes), m, acc="GSE112366", disease_class="gut", kind="log2",
       title="Crohn's disease ileum biopsies before and after ustekinumab or placebo (UNITI)",
       notes="Response = GEO 'i-wk8 response' (clinical response at induction week 8). Treatment = induction arm / maintenance arm. Severity = ileal SES-CD "
             "at the biopsy (missing where '.'). Persons are CNTO1275CRD3002-ids; normal controls one biopsy each. Not every person has baseline AND a later biopsy. "
             "No age/sex/batch/clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
for late in ("week 8", "week 44"):
    both = set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint == late].person)
    print("both baseline+", late, len(both), c[c.person.isin(both)].drop_duplicates("person").response.value_counts().to_dict())
