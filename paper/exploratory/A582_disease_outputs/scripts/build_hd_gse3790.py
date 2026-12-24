"""Bundle: Huntington's disease, GSE3790 (caudate, cerebellum, frontal cortex BA4 / BA9 of the same brains; U133A + U133B)."""
import numpy as np
import pandas as pd
import bundle as B

n = "hd_brain_gse3790"
d = B.series_matrix(n, "GSE3790")
parts, metas = [], []
for gpl, (m, x) in d.items():
    t = m.title.str.replace(r"\s+", " ", regex=True).str.extract(r"^(\S+) (.+?) ([AB])\s*$")
    t.index = m.index
    e = B.array_matrix(n, gpl, x)
    e.index = [t.loc[i, 0] + "|" + t.loc[i, 1] for i in e.index]   # one row per brain x region, both chips joined
    parts.append(e)
    metas.append(pd.DataFrame({"person": t[0].values, "region": t[1].values}, index=t[0].values + "|" + t[1].values))
x = pd.concat(parts, axis=1)
x = x.loc[:, ~x.columns.duplicated()]
x = x.groupby(level=0).first()
m = pd.concat(metas).groupby(level=0).first()
hc = m.person.str.startswith("HC")
m = m.assign(arm=np.where(hc, "control", "case"), condition=np.where(hc, "control", "Huntington"),
             tissue=m.region.map({"CN": "caudate", "CB": "cerebellum", "FC BA4": "frontal cortex BA4", "FC BA9": "frontal cortex BA9"}),
             batch="U133A+U133B")
B.save(n, x, m, acc="GSE3790", disease_class="brain", kind="log2",
       title="Huntington's disease and control brains: caudate, cerebellum, frontal cortex",
       notes="person = brain number from the sample title (same id in every region); controls are the HC-prefixed ids. No Vonsattel grade, age or "
             "sex in GEO (grade is in the paper supplement). Both Affymetrix chips (A, B) joined per sample; no array-batch or date given. "
             "Arms from one study; not known whether control brains came from another bank.")
