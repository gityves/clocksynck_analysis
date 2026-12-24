"""Bundle: hidradenitis suppurativa lesional and non-lesional skin at baseline of a trial (GSE72702)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n, acc = "dz_skin_hs_gse72702", "GSE72702"
(m, probes), = B.series_matrix(n, acc).values()
les = m.skin.eq("lesion")
m["person"] = "S" + m.subject
m["tissue"] = np.where(les, "skin lesional", "skin uninvolved")
m["arm"] = np.where(les, "case", "control")
m["condition"] = "hidradenitis suppurativa"
m["timepoint"] = "baseline"
B.save(n, B.array_matrix(n, "GPL13158", probes), m, acc=acc, disease_class="skin_inflamed", kind="log2",
       title="Hidradenitis suppurativa lesional and non-lesional skin, baseline",
       notes="17 lesional and 13 non-lesional samples, so only 13 pairs; baseline of a trial (before treatment only). No age, sex, batch, clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.groupby("person").tissue.nunique().eq(2).sum())
