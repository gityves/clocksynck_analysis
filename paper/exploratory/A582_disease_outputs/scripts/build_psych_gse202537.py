"""Bundle: nucleus accumbens, caudate and putamen of psychosis and matched controls (GSE202537; counts, local files)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "psych_striatum_gse202537"
P = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/psych_multiregion/GSE202537/"
C.use_local(n, [P + "GSE202537_series_matrix.txt.gz", P + "GSE202537_NAc_Cau_Put_counts_corrected.csv.gz"])
(m, _), = B.series_matrix(n, "GSE202537").values()
x = pd.read_csv(P + "GSE202537_NAc_Cau_Put_counts_corrected.csv.gz", index_col=0).T.astype(np.float32)
x = C.ensembl_to_symbol(x)
x.index = x.index.map(dict(zip(m.title.str.extract(r"\[(\w+)\]")[0], m.index)))
x = x[x.index.notna()]
ds = m["disease state"]
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person=m["patients_id"], tissue=m.tissue, arm=np.where(ds == "match control", "control", "case"),
             condition=ds.replace({"match control": "control"}), age=g("age"), sex=m.gender.str.lower(), batch=m["sequence id"],
             pmi=g("pmi"), rin=g("rin"), bmi=g("bmi"), ph=g("ph"), storage_time=g("tissuestoragetime"), manner_of_death=m["manner of death"],
             tod_estimate_authors=g("corrected.tod"))
B.save(n, x, m, acc="GSE202537", disease_class="psychiatric", kind="counts",
       title="Striatum (NAc, caudate, putamen) in schizophrenia and bipolar psychosis with matched controls",
       notes="Authors' 'corrected' count matrix (local). Same donor id over the three regions. batch = sequence id (flow cell). tod_estimate_authors is the "
             "authors' expression-derived time-of-day estimate, kept only as given (derived from expression: do not use it as an independent covariate). "
             "Cases are matched to controls by the authors; manner of death differs (suicide in cases).")
