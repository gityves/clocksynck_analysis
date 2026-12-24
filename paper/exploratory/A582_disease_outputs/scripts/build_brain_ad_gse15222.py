"""Bundle: cortex, Alzheimer's and neurologically normal controls (GSE15222; Illumina Sentrix, intensities)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "brain_ad_gse15222"
(m, x), = B.series_matrix(n, "GSE15222").values()
ad = m.title.str.startswith("WGAAD")
g = lambda c: pd.to_numeric(m[c], errors="coerce")
sex = np.where(ad, m.gender.str.lower(), np.where(m.description.str.contains("female"), "female", np.where(m.description.str.contains("male"), "male", None)))
m = m.assign(person=m.title, tissue="cortex", arm=np.where(ad, "case", "control"), condition=np.where(ad, "Alzheimer's disease", "neurologically normal control"),
             age=g("age"), sex=pd.Series(sex, index=m.index), pmi_hours=g("pmi"), batch=np.where(ad, "AD set (released 2009)", "control set (released 2007)"))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE15222", disease_class="neurodegeneration", kind="log2",
       title="Cortex: Alzheimer's (176) and neurologically normal controls (187), Illumina",
       notes="Intensities (linear, logged once by array_matrix), not ratios. Controls were released in a separate batch (2007) from AD cases (2009): arm is fully confounded "
             "with batch (column batch). Age and PMI only recorded for AD cases; controls have sex from the description only (all Caucasian). Cortical region not named. "
             "Sentrix HumanRef-8 style probes: see clock genes present in the check line.")
