"""Bundle: hidradenitis suppurativa skin against control skin (GSE154773, NCBI counts; whole-blood samples dropped)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_skin_hs_gse154773", "GSE154773"
(m, _), = B.series_matrix(n, acc).values()
m = m[m.title.str.endswith(":skin")].copy()
m["person"] = m.title.str.split(":").str[0]
m["tissue"] = "skin lesional" if False else np.where(m.condition.eq("HS"), "skin lesion (HS)", "skin healthy")
m["arm"] = np.where(m.condition.eq("HS"), "case", "control")
m["condition"] = np.where(m.condition.eq("HS"), "hidradenitis suppurativa", "healthy")
m["timepoint"] = "baseline"
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="skin_inflamed", kind="counts",
       title="Hidradenitis suppurativa skin against control skin",
       notes="Whole-blood samples of the series were dropped. 22 HS vs 10 controls (control arm below 15). Unpaired (no own uninvolved skin). Whether HS biopsies are lesional is "
             "not stated in the GEO sample table. No age, sex, batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.arm.value_counts().to_dict())
