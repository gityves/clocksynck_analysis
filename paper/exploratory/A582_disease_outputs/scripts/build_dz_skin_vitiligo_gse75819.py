"""Bundle: vitiligo lesional against normal-looking skin of the same person, 15 patients (GSE75819, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401
import build_tx_local as L

n, acc = "dz_skin_vitiligo_gse75819", "GSE75819"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
les = m.source_name_ch1.eq("Lesional Skin")
m["person"] = m.title.str.extract(r"^(VD\d+)")[0]
m["tissue"] = np.where(les, "skin lesional", "skin uninvolved")
m["arm"] = np.where(les, "case", "control")
m["condition"] = "vitiligo"
m["timepoint"] = "baseline"
B.save(n, B.array_matrix(n, "GPL6884", probes), m, acc=acc, disease_class="skin_inflamed", kind="log2",
       title="Vitiligo lesional and non-lesional skin (15 patients)",
       notes="Local copy. 15 pairs (the minimum). Labels: VDnnV = lesional ('V'), VDnnN = non-lesional ('N') as read from the source_name. No age, sex, batch, clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("person").tissue.nunique().eq(2).sum())
