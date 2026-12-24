"""Bundle: autoimmune and H. pylori gastritis gastric mucosa against normal mucosa (GSE233973)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n, acc = "dz_stomach_gastritis_gse233973", "GSE233973"
(m, probes), = B.series_matrix(n, acc).values()
t = m.tissue
ctrl = t.eq("Normal gastric mucosa")
m["person"] = m.title
m["tissue"] = "gastric mucosa"
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = t.map({"Normal gastric mucosa": "healthy", "Gastric mucosa with autoimmune gastritis": "autoimmune gastritis",
                        "Gastric mucosa with H. pylori-associated gastritis": "H. pylori gastritis"})
m["timepoint"] = "baseline"
m["sex"] = m.gender.map({"Male": "M", "Female": "F"})
m["batch"] = m.title.str[:2]        # two-letter title prefix = site code (last letter of the code encodes group A, H, N)
B.save(n, B.array_matrix(n, "GPL21185", probes), m, acc=acc, disease_class="oesophagus_stomach", kind="log2",
       title="Autoimmune and H. pylori gastritis gastric mucosa against normal mucosa",
       notes="14 autoimmune + 13 H. pylori vs 9 normal (control arm below 15; no larger stomach cohort verified). Persons = one sample each. The two-letter title prefix is "
             "kept as batch (probably the collection site; most of the H. pylori samples come from TD and SK, see crosstab). No age or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(pd.crosstab(m.condition, m.batch).to_string())
