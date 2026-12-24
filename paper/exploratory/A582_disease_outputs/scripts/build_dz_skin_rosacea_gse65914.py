"""Bundle: rosacea facial skin (ETR, PPR, PhR) against healthy volunteers, two biopsies per person (GSE65914)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n, acc = "dz_skin_rosacea_gse65914", "GSE65914"
(m, probes), = B.series_matrix(n, acc).values()
x = m.title.str.extract(r"\[GRDS0027_(.+)_(\d)\]")
hv = m.group.eq("Healthy volunteer")
m["person"] = np.where(hv, "ctrl_", "R_") + x[0].str.replace(" ", "")
m["tissue"] = np.where(hv, "facial skin healthy", "facial skin lesional")
m["arm"] = np.where(hv, "control", "case")
m["condition"] = np.where(hv, "healthy", "rosacea")
m["subtype"] = m.group.str.extract(r"\((\w+)\)")[0]
m["timepoint"] = "baseline rep " + x[1]
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin_inflamed", kind="log2",
       title="Rosacea facial skin against healthy volunteers",
       notes="Two samples per person (suffix _1/_2 in the title, probably two biopsies; GEO does not say): column timepoint carries 'rep 1'/'rep 2', treat as replicates. "
             "19 rosacea persons (14 ETR samples = 7 persons, 12 PPR = 6, 12 PhR = 6) vs 10 healthy volunteers (control arm below 15). No age, sex, batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("arm").person.nunique().to_dict(), m.groupby("person").size().value_counts().to_dict())
