"""Bundle: subcutaneous white adipose tissue, obese and non-obese women (GSE25401)."""
import numpy as np, pandas as pd
import bundle as B

n = "t2d_fat_gse25401"
(m, x), = B.series_matrix(n, "GSE25401").values()
grp = m.title.str.extract(r"_(\w+) ")[0]
m = m.assign(person="wat_" + m.title.str.extract(r"\[(\d+)\]")[0], tissue="white adipose tissue", arm=np.where(grp == "Obese", "case", "control"),
             condition=grp, age=pd.to_numeric(m.age, errors="coerce"), sex=m.genotype)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE25401", disease_class="obesity", kind="log2",
       title="White adipose tissue of obese and non-obese women",
       notes="All women; one sample per person (running id from title); depot not stated in the metadata (described as white adipose tissue). "
             "No BMI value in GEO columns beyond the group label; no batch.")
