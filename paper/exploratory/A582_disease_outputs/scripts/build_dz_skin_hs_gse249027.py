"""Bundle: hidradenitis suppurativa lesional against non-lesional skin, 15 patients (GSE249027, NCBI counts)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_skin_hs_gse249027", "GSE249027"
(m, _), = B.series_matrix(n, acc).values()
les = m["tissue type"].eq("Lesional")
m["person"] = m["subject id"].str.replace(" ", "")
m["tissue"] = np.where(les, "skin lesional", "skin uninvolved")
m["arm"] = np.where(les, "case", "control")
m["condition"] = "hidradenitis suppurativa"
m["timepoint"] = "baseline"
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="skin_inflamed", kind="counts",
       title="Hidradenitis suppurativa lesional and non-lesional skin (15 patients)",
       notes="Small: 15 patients, but NCBI counts cover only 27 of the 30 samples, leaving 12 complete lesional/non-lesional pairs (below 15). No age, sex, batch, clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(len(m), m.groupby("person").tissue.nunique().eq(2).sum())
