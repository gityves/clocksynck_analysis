"""Bundle: oesophageal biopsies, eosinophilic oesophagitis in families, with normal and unaffected relatives (GSE250595)."""
import numpy as np, pandas as pd
import bundle as B

n = "gut_eoe_gse250595"
(m, _), = B.series_matrix(n, "GSE250595").values()
eoe = m.genotype == "EoE"
pre = m.title.str.extract(r"^(\d+)X")[0]
m = m.assign(person=m.title.str.split(",").str[0], tissue="oesophagus", arm=np.where(eoe, "case", "control"),
             condition=m.genotype.map({"EoE": "eosinophilic oesophagitis", "Normal": "normal", "UNAFFECTED": "unaffected relative"}), batch=pre,
             group=m.genotype)
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250595/suppl/GSE250595_EOE_counts.txt.gz")
a = B.fetch(n, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
x = pd.read_csv(f, sep="\t", index_col=0).T.astype(np.float32)
ann = pd.read_csv(a, sep="\t", dtype=str, usecols=["EnsemblGeneID", "Symbol"]).dropna().drop_duplicates("EnsemblGeneID").set_index("EnsemblGeneID").Symbol
x.columns = B._symbols(ann.reindex(x.columns).fillna(""))
x = B._collapse(x, "sum")
x.index = x.index.map(dict(zip(m.description, m.index)))
B.save(n, x, m, acc="GSE250595", disease_class="gut", kind="counts",
       title="Familial eosinophilic oesophagitis: oesophageal biopsies",
       notes="43 EoE, 19 normal and 6 unaffected relatives as controls (25). Familial design: relatives may share family and are probably related to cases "
             "(no family id in GEO). batch = first number of the sample name (3 prefixes), probably sequencing run; all EoE and unaffected relatives are in batch 19468, 8 of 19 normals in two other batches (arm partly confounded with batch). "
             "FFPE tissue blocks (leftover clinical samples, RNA from fixed tissue: 3' bias/degradation likely, differs from fresh biopsy cohorts); authors' count matrix (GRCh38 Ensembl ids mapped to symbols). No age/sex in GEO, no severity.")
