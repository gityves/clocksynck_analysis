"""Bundle: PFC (BA46), hippocampus and associative striatum, schizophrenia / bipolar / MDD / controls (GSE53987; local series matrix)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "psych_3region_gse53987"
P = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/psych_multiregion/GSE53987/"
C.use_local(n, [P + "GSE53987_series_matrix.txt.gz"])
(m, x), = B.series_matrix(n, "GSE53987").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
ds = m["disease state"]
m = m.assign(person=m.title, tissue=m.tissue, arm=np.where(ds == "control", "control", "case"), condition=ds, age=g("age"), sex=m.gender.map({"M": "male", "F": "female"}),
             pmi=g("pmi"), ph=g("ph"), rin=g("rin"), race=m.race)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE53987", disease_class="psychiatric", kind="log2",
       title="Three brain regions in schizophrenia, bipolar disorder, MDD and controls",
       notes="Sample names (region-specific running numbers) do not give donor ids, so each sample is its own person; the three regions come from the same cohort "
             "(18-19 per group-region) and could be paired if the donor key is found. No batch in GEO.")
