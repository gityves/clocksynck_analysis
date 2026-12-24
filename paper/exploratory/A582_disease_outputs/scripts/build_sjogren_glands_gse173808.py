"""Bundle: Sjogren's disease, parotid and labial salivary gland of the same person, GSE173808 (sicca-negative as controls)."""
import numpy as np
import pandas as pd
import bundle as B
from build_common import to_symbols

n = "sjogren_glands_gse173808"
(plat, (m, _)), = B.series_matrix(n, "GSE173808").items()
num = lambda c: pd.to_numeric(m[c], errors="coerce")
pos = m["acr eular"] == "positive"
m = m.assign(person=m.sjnumber, arm=np.where(pos, "case", "control"),
             condition=np.where(pos, "Sjogren (ACR/EULAR positive)", "sicca, ACR/EULAR negative"),
             tissue=m.tissue, severity=num("essdai"), age=num("age"), sex=m.sex.str.lower(),
             focus_score=np.where(m.tissue == "parotid gland", num("parotid focus score"), num("labial focus score")),
             infiltration=np.where(m.tissue == "parotid gland", m["parotid infiltration phenotype"], m["labial infiltration phenotype"]),
             ssa=m.ssa, batch=m.description.str.extract(r"-(\d{8})")[0])
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE173nnn/GSE173808/suppl/GSE173808_Raw_gene_counts_matrix.csv.gz")
x = pd.read_csv(f, index_col=0, low_memory=False)
x = x.loc[x.index.str.startswith("ENSG"), x.columns.isin(m.description)].astype(np.float32).T   # Ensembl ids x library names
x = to_symbols(x, n)
x = x.loc[m.description.values].set_axis(m.index)
B.save(n, x, m, acc="GSE173808", disease_class="gland_autoimmune", kind="counts",
       title="Sjogren's disease: parotid and labial gland of the same person",
       notes="BELOW THRESHOLD: 59 persons (39 ACR/EULAR positive, 20 negative); the negative arm is under 25 persons. Kept for its two glands per person "
             "(55 persons have both). Controls are sicca patients not meeting criteria, not healthy people. severity = ESSDAI. "
             "Authors' count matrix (NCBI counts cover only 37 of the 114 samples). batch = run date from the sample name (YYYYMMDD of the library prefix); check it against arm. Persons matched across glands by sjnumber.")
