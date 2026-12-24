"""Bundle: synovial biopsies, rheumatoid arthritis / osteoarthritis / normal, GSE89408 (authors' count matrix)."""
import numpy as np
import pandas as pd
import bundle as B

n = "ra_synovium_gse89408"
(plat, (m, _)), = B.series_matrix(n, "GSE89408").items()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89408/suppl/GSE89408_GEO_count_matrix_rename.txt.gz")
x = pd.read_csv(f, sep="\t", index_col=0)
x = x[~x.index.str.contains(":")]                      # ambiguous 'symbol:ENSG' duplicates dropped
x.index = B._symbols(x.index)
x = B._collapse(x.T.astype(np.float32), "sum")
grp = {"normal_tissue": "healthy tissue", "RA_tissue": "rheumatoid arthritis tissue", "OA_tissue": "osteoarthritis tissue",
       "AG_tissue": "arthralgia tissue", "undiff_tissue": "undifferentiated arthritis tissue"}
key = {f"{grp[c.rsplit('_', 1)[0]]} {c.rsplit('_', 1)[1]}": c for c in x.index}   # column "RA_tissue_37" <-> title "rheumatoid arthritis tissue 37"
assert m.title.isin(key).all()
x = x.loc[m.title.map(key).values].set_axis(m.index)
d = m.disease
m = m.assign(person=m.title, tissue="synovium", arm=np.where(d == "Normal", "control", "case"),
             condition=d.replace({"Normal": "control", "Rheumatoid arthritis (established)": "RA established",
                                  "Rheumatoid arthritis (early)": "RA early", "Osteoarthritis": "OA"}),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.sex.map({"F": "female", "M": "male"}),
             acpa=m["acpa positivity"].replace({"NA": np.nan}))
B.save(n, x, m, acc="GSE89408", disease_class="joint", kind="counts",
       title="Synovial biopsies: RA (early, established), OA, arthralgia, undifferentiated arthritis, normal",
       notes="Authors' count matrix (fractional counts; no NCBI counts). Columns matched to GSMs by group and running number in the title. "
             "arm control = 28 normal synovium only; case = RA, OA, arthralgia and undifferentiated arthritis (22 OA, 10 arthralgia, 6 undifferentiated). "
             "No severity, no batch in GEO. Normal-tissue source (healthy volunteers vs surgical patients) not stated.")
