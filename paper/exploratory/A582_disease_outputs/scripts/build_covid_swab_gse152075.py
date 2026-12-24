"""Bundle: nasopharyngeal swabs, SARS-CoV-2 positive and negative, GSE152075 (authors' counts)."""
import numpy as np
import pandas as pd
import bundle as B

n = "covid_swab_gse152075"
(plat, (m, _)), = B.series_matrix(n, "GSE152075").items()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152075/suppl/GSE152075_raw_counts_GEO.txt.gz")
x = pd.read_csv(f, sep=r"\s+", index_col=0)
x.index = B._symbols(x.index)
x = B._collapse(x.T.astype(np.float32), "sum")
x = x.loc[m.title.values].set_axis(m.index)
pos = m["sars-cov-2 positivity"] == "pos"
m = m.assign(person=m.title, tissue="nasopharyngeal swab", arm=np.where(pos, "case", "control"),
             condition=np.where(pos, "COVID-19 (SARS-CoV-2 positive)", "SARS-CoV-2 negative"), age=pd.to_numeric(m.age, errors="coerce"),
             sex=m.gender.map({"F": "female", "M": "male"}), batch=m.sequencing_batch, severity=pd.to_numeric(m.n1_ct, errors="coerce") * -1)
B.save(n, x, m, acc="GSE152075", disease_class="infection", kind="counts",
       title="Nasopharyngeal swabs: SARS-CoV-2 positive and negative",
       notes="Authors' count matrix (no NCBI counts). STRONG batch confound: 54 negatives sit almost only in sequencing batches R (14), S (20), T (3), "
             "U (16) and one in C, while 430 positives are spread over A-U (only 9 + 8 in R and T, none in S, U). A within-batch contrast is possible only in R and T. "
             "severity = minus N1 Ct (higher = more viral RNA), positives only. Controls are PCR-negative symptomatic or screened people, not healthy "
             "volunteers; sex not collected for 53 (mostly negatives).")
