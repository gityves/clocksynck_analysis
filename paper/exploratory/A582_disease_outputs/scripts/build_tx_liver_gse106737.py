"""Bundle: NAFLD/NASH liver biopsies at baseline and one year (GSE106737, Antwerp, bariatric surgery responders and others)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_hugene2 as H

n = "tx_liver_gse106737"
(m, probes), = B.series_matrix(n, "GSE106737").values()
t = m.title.str.extract(r"^(Pair|patients)[-_](\d+)[-_](\w+?)[-_](baseline|followup)")
m["person"] = t[0].str.lower() + "_" + t[1]
m["sex"] = t[2].map({"female": "F", "male": "M"})
m["timepoint"] = t[3].map({"baseline": "baseline", "followup": "month 12"})
m["arm"], m["tissue"] = "case", "liver biopsy"
m["condition"] = np.where(m.title.str.contains("NONASH"), "obesity, no NASH", "NASH")
m["liver_status"] = np.where(m.title.str.contains("NONASH"), "no NASH", np.where(m.title.str.contains("NASH"), "NASH", "NASH (from series design)"))
m["T2D"] = m.title.str.extract(r"_(NOT2D|T2D)$")[0].map({"T2D": "yes", "NOT2D": "no"})
g = m["patient group"]
m["treatment"] = np.where(g.eq("1"), "Roux-en-Y gastric bypass", "weight-loss intervention (type not in GEO)")
m["response"] = pd.Series(np.where(g.eq("1"), "responder", ""), index=m.index).replace("", np.nan)
m["batch"] = "group " + g
H.install(n)
B.save(n, B.array_matrix(n, "GPL16686", probes), m, acc="GSE106737", disease_class="liver", kind="log2",
       title="Liver biopsies at baseline and one year in NASH/NAFLD (Antwerp)",
       notes="Patient group 1 (21 pairs) = NASH patients who improved histologically one year after Roux-en-Y gastric bypass (series title); response is set only "
             "for them. Groups 2 and 3 (10 pairs each) are not described in GEO (treatment unknown); group 4 (29 persons, titles 'patients_N_..._baseline_NASH/NONASH_T2D/NOT2D') "
             "has baseline only. Person id = pair_N (Pair-N titles) or patients_N (group 4); the two numberings overlap (same N in both) and could be the same people, which cannot be checked from GEO, so they are kept as different persons. batch column holds the patient group. May overlap with GSE83452 (same clinic). "
             "No age/clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
both = set(m[m.timepoint == "baseline"].person) & set(m[m.timepoint == "month 12"].person)
print("both:", len(both), m[m.person.isin(both)].drop_duplicates("person").batch.value_counts().to_dict(), m.person.nunique())
