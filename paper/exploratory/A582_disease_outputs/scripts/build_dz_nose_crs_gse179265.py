"""Bundle: nasal polyps of Caucasian and Japanese CRSwNP patients against healthy uncinate process (GSE179265, NCBI counts)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_nose_crs_gse179265", "GSE179265"
(m, _), = B.series_matrix(n, acc).values()
ds = m["disease state"]
ctrl = ds.eq("Healthy control")
m["person"] = m.title
m["tissue"] = np.where(ctrl, "uncinate process control", "nasal polyp")
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", "chronic rhinosinusitis with nasal polyps")
m["timepoint"] = "baseline"
m["ancestry"] = ds.map({"Healthy control": "Caucasian", "Caucasian chronic rhinosinusitis with nasal polyp": "Caucasian", "Japanese chronic rhinosinusitis with nasal polyp": "Japanese"})
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="nose_sinus", kind="counts",
       title="Nasal polyps (Caucasian and Japanese) against healthy uncinate process",
       notes="7 controls only (control arm below 15; second cohort for the class). Ancestry confounds with site/collection for the Japanese polyps (column ancestry; control ancestry "
             "assumed Caucasian from the study design, not stated per sample). No age, sex, batch, clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("arm").person.nunique().to_dict())
