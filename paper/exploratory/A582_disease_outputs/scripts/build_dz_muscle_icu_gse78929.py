"""Bundle: vastus lateralis of ICU survivors at day 7 and month 6 after ICU discharge, with healthy controls (GSE78929)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n, acc = "dz_muscle_icu_gse78929", "GSE78929"
(m, probes), = B.series_matrix(n, acc).values()
t = m.title
ctrl = t.str.contains("Healthy control")
m["person"] = np.where(ctrl, "ctrl_", "ICU_") + t.str.extract(r"Subject (\d+)")[0]
m["tissue"] = "skeletal muscle (vastus lateralis)"
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", "post-critical illness" )
m["timepoint"] = np.where(ctrl, "baseline", np.where(t.str.contains("Month 6"), "month 6", "day 7"))
m["subtype"] = np.where(ctrl, "none", np.where(t.str.contains("ICUAW"), "ICU-acquired weakness", "no ICUAW label in title"))
m["age"] = pd.to_numeric(m.age, errors="coerce")
m["sex"] = m.sex
B.save(n, B.array_matrix(n, "GPL10558", probes), m, acc=acc, disease_class="muscle_critical_illness", kind="log2",
       title="Quadriceps of ICU survivors (day 7 and month 6 after discharge) and healthy controls",
       notes="Subjects 1-10 have ICUAW at day 7 and month 6 (paired); subjects 11-14 only a day-7 sample without the ICUAW label. 8 healthy controls (control arm below 15). "
             "WARNING: values are gene-centred (clock-gene means 0), absolute levels lost. Not sampled during ICU stay: a post-ICU contrast, not a critical-illness one. Controls and cases were collected in one study; no batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("arm").person.nunique().to_dict(), m.groupby("person").timepoint.nunique().eq(2).sum())
