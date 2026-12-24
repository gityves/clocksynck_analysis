"""Bundle: cutaneous sarcoidosis lesion and non-lesional skin (GSE32887, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401
import build_tx_local as L

n, acc = "dz_skin_sarcoid_gse32887", "GSE32887"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
les = m.phenotype.eq("Skin Lesion")
m["person"] = "S" + m.subject
m["tissue"] = np.where(les, "skin lesional", "skin uninvolved")
m["arm"] = np.where(les, "case", "control")
m["condition"] = "cutaneous sarcoidosis"
m["timepoint"] = "baseline"
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin_inflamed", kind="log2",
       title="Cutaneous sarcoidosis lesional and non-lesional skin",
       notes="Local copy. 20 subjects, 15 lesional and 16 non-lesional samples; only 11 persons have both (below 15 pairs). No age, sex, batch, clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("person").tissue.nunique().eq(2).sum())
