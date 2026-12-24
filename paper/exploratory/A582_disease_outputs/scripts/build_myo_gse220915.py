"""Bundle: muscle biopsies of idiopathic inflammatory myopathy subtypes against normal muscle (GSE220915; authors' counts)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "myositis_gse220915"
(m, _), = B.series_matrix(n, "GSE220915").values()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220915/suppl/GSE220915_anonym_counts_hg38.tsv.gz")
x = pd.read_csv(f, sep="\t", index_col=0).T.astype(np.float32)
x = C.ensembl_to_symbol(x)
x.index = x.index.map(dict(zip(m.title.str.extract(r"^(sample_\d+)")[0], m.index)))
dx = m.diagnosis
m = m.assign(person=m.title, tissue="skeletal muscle", arm=np.where(dx == "normal muscle", "control", "case"),
             condition=dx.str.extract(r"\((\w+)\)")[0].map({"IMNM": "immune-mediated necrotising myopathy", "DM": "dermatomyositis", "AS": "antisynthetase syndrome", "IBM": "inclusion body myositis"}).fillna("normal muscle"))
B.save(n, x, m, acc="GSE220915", disease_class="muscle", kind="counts",
       title="Myositis muscle (IMNM, DM, AS, IBM; 132) and normal muscle (33)",
       notes="Authors' (non-integer, quantified) count matrix, Ensembl ids mapped to symbols. Each sample its own person (anonymised running ids). "
             "No age/sex/batch/severity in GEO; source of normal muscle (biopsy vs other) not stated.")
