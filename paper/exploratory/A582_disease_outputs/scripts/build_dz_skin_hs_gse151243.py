"""Bundle: hidradenitis suppurativa lesion against own perilesional skin, 20 patients (GSE151243, NCBI counts)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_skin_hs_gse151243", "GSE151243"
(m, _), = B.series_matrix(n, acc).values()
les = m.tissue_type.eq("Lesion")
m["person"] = m.patient_id
m["tissue"] = np.where(les, "skin lesional", "skin perilesional")
m["arm"] = np.where(les, "case", "control")
m["condition"] = "hidradenitis suppurativa"
m["timepoint"] = "baseline"
m["sex"], m["age"] = m.gender, pd.to_numeric(m.age, errors="coerce")
m["bmi"] = pd.to_numeric(m.bmi, errors="coerce")
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="skin_inflamed", kind="counts",
       title="Hidradenitis suppurativa lesion and perilesional skin (20 patients)",
       notes="20 lesion/perilesion pairs of one collection (arm control = the same person's perilesional skin, which is near the lesion and may be inflamed). "
             "Columns age, sex, bmi, race, smoker. No healthy controls, batch or clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("person").tissue.nunique().eq(2).sum())
