"""Bundle: nasopharyngeal swabs, SARS-CoV-2, other viruses, no virus, GSE156063 (authors' counts)."""
import numpy as np
import pandas as pd
import bundle as B
from build_common import to_symbols

n = "swab_virus_gse156063"
(plat, (m, _)), = B.series_matrix(n, "GSE156063").items()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156063/suppl/GSE156063_swab_gene_counts.csv.gz")
x = pd.read_csv(f, index_col=0).T.astype(np.float32)
x = to_symbols(x, n)
x = x.loc[m.description.values].set_axis(m.index)
d = m["disease state"]
m = m.assign(person=m.description, tissue="nasopharyngeal swab", arm=np.where(d == "no virus", "control", "case"),
             condition=d.replace({"no virus": "control (no virus)", "SC2": "SARS-CoV-2", "other virus": "other virus"}),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.gender.map({"F": "female", "M": "male"}),
             viral_pcr=pd.to_numeric(m["sars-cov-2 pcr"], errors="coerce"))
B.save(n, x, m, acc="GSE156063", disease_class="infection", kind="counts",
       title="Nasopharyngeal swabs: SARS-CoV-2, other respiratory viruses, no virus",
       notes="Authors' count matrix (no NCBI counts). Controls are symptomatic patients with no virus detected (100), not healthy volunteers. "
             "No batch column in GEO. One swab per person (id = RR057e_ number).")
