"""Bundle: obese patients' liver biopsies at baseline and one year after bariatric surgery or diet (GSE83452, Antwerp)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_hugene2 as H

n = "tx_liver_gse83452"
(m, probes), = B.series_matrix(n, "GSE83452").values()
t = m.title.str.extract(r"biopsy (\d+)(?: \((\d+)\))?")
fu = m.time.eq("follow-up")
m["person"] = np.where(fu, np.where(t[1].notna(), "P" + t[1].fillna(""), "unpaired_" + t[0]), "P" + t[0])
m["timepoint"] = np.where(fu, "month 12", "baseline")
m["arm"], m["condition"], m["tissue"] = "case", "obesity with NAFLD work-up", "liver biopsy"
m["liver_status"] = m["liver status"]       # histological NASH status at this biopsy
m["treatment"] = m["type of intervention"].map({"BS": "bariatric surgery", "Diet": "diet restriction"})
m["age"] = pd.to_numeric(m.age, errors="coerce")
m["sex"] = m.gender.map({"female": "F", "male": "M"})
m["batch"] = m["scan date"]
H.install(n)
B.save(n, B.array_matrix(n, "GPL16686", probes), m, acc="GSE83452", disease_class="liver", kind="log2",
       title="Liver biopsies of obese patients before and one year after bariatric surgery or diet",
       notes="Pairing from the sample names: a follow-up named 'patient N (k)' is the same person as baseline 'patient k' (GEO overall design). 79 follow-ups, "
             "of which only those with a bracket are paired; the rest are labelled unpaired_N and carry no baseline. No response label; liver_status = NASH / no NASH / "
             "undefined at each biopsy (NASH resolution can be read from it). batch = array scan date. Age is the baseline age. May overlap with GSE106737 "
             "(same Antwerp clinic).")
m = pd.read_csv(B.ROOT / n / "meta.csv")
both = set(m[m.timepoint == "baseline"].person) & set(m[m.timepoint == "month 12"].person)
print("both:", len(both), m[m.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
print(m[m.person.isin(both)].groupby("person").liver_status.agg(lambda s: tuple(s)).value_counts().head(6).to_dict())
