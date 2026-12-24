"""Bundle: chronic rhinosinusitis with nasal polyps, polyp and own inferior turbinate, against control turbinate (GSE136825, NCBI counts)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_nose_crs_gse136825", "GSE136825"
(m, _), = B.series_matrix(n, acc).values()
t = m.tissue
num = m.title.str.extract(r"(\d+)$")[0]
m["person"] = np.where(t.eq("Control Inferior Turbinate"), "CC_" + num, "CRS_" + num)
m["tissue"] = t.map({"Nasal Polyp Tissue": "nasal polyp", "Nasal Polyp Inferior Turbinate": "inferior turbinate of CRSwNP patient",
                     "Control Inferior Turbinate": "inferior turbinate control"})
m["arm"] = np.where(t.eq("Nasal Polyp Tissue"), "case", "control")
m["condition"] = np.where(t.eq("Control Inferior Turbinate"), "non-CRS control", "chronic rhinosinusitis with nasal polyps")
m["timepoint"] = "baseline"
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="nose_sinus", kind="counts",
       title="Chronic rhinosinusitis with nasal polyps: polyp, own turbinate, control turbinate",
       notes="Polyp samples are titled 'PY N' and the same patient's inferior turbinate 'SCP N' (pairing inferred from the shared number, 33 pairs; GEO does not state it). "
             "Controls 'CC N' are non-CRS inferior turbinates (28). Case polyps vs control turbinate also differ in tissue (polyp vs turbinate): use the patient's own turbinate for a "
             "tissue-matched contrast. One study, one platform; no age, sex, batch or clock time in GEO (CC ids may encode collection batches).")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("tissue").person.nunique().to_dict(), "pairs:", m[m.person.str.startswith("CRS")].groupby("person").tissue.nunique().eq(2).sum())
