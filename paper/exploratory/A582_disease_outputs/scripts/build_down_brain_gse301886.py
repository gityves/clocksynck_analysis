"""Bundle: fetal brain (DLPFC, hippocampus), trisomy 21 and euploid controls (GSE301886; RNA-seq, authors' counts)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "down_fetalbrain_gse301886"
(m, _), = B.series_matrix(n, "GSE301886").values()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE301nnn/GSE301886/suppl/GSE301886_T21_raw_counts.txt.gz")
x = pd.read_csv(f, sep="\t", index_col=0).T.astype(np.float32)
x = C.ensembl_to_symbol(x)
lib = m.description.str.extract(r"(R\d+)")[0]
x.index = x.index.map(dict(zip(lib, m.index)))
x = x[x.index.notna()]
t21 = m.karyotype == "T21"
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person=lib, tissue=m.tissue, arm=np.where(t21, "case", "control"), condition=np.where(t21, "trisomy 21", "euploid control"), age=g("gestational age"),
             sex=m.sex.str.lower(), rin=g("rin"), race=m.race)
B.save(n, x, m, acc="GSE301886", disease_class="congenital", kind="counts",
       title="Fetal DLPFC and hippocampus, trisomy 21 (40 samples) and euploid controls (54)",
       notes="FETAL tissue: gestational age 13-22 weeks is in `age` (weeks, not years); a developmental clock is not an adult one. Library ids are per sample, so the two "
             "regions of one fetus cannot be linked (47 per region, presumably same donors): each sample is its own person. Authors' raw counts (Ensembl ids mapped), "
             "sex and RIN given; no batch in GEO.")
