"""Bundle: Barrett's oesophagus against normal oesophageal squamous epithelium (GSE26886; carcinomas of the series dropped)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n, acc = "dz_eso_barrett_gse26886", "GSE26886"
(m, probes), = B.series_matrix(n, acc).values()
t = m["tissue type"]
m = m[t.isin(["Barrett's esophagus", "esophageal squamous epithelium"])].copy()
t = m["tissue type"]
m["person"] = m.title
m["tissue"] = np.where(t.eq("Barrett's esophagus"), "oesophagus Barrett metaplasia", "oesophagus squamous epithelium")
m["arm"] = np.where(t.eq("Barrett's esophagus"), "case", "control")
m["condition"] = np.where(t.eq("Barrett's esophagus"), "Barrett's oesophagus", "healthy")
m["timepoint"] = "baseline"
B.save(n, B.array_matrix(n, "GPL570", probes.loc[:, m.index]), m, acc=acc, disease_class="oesophagus_stomach", kind="log2",
       title="Barrett's oesophagus against normal squamous oesophageal epithelium",
       notes="Adenocarcinoma and squamous carcinoma samples of the series are dropped. Cases and controls are different persons with different epithelia (metaplasia vs "
             "squamous): the contrast confounds disease with tissue type. WARNING: values are gene-centred (clock-gene means about 0), levels across genes not comparable. One id per sample; no age, sex, batch or clock time in GEO. 20 vs 19.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.arm.value_counts().to_dict())
