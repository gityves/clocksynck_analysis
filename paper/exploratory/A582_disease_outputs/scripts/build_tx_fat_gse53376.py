"""Bundle: subcutaneous adipose of women before and after surgery-induced weight loss (GSE53376)."""
import pandas as pd
import bundle as B
import build_tx_hugene2 as H

n, acc = "tx_fat_gse53376", "GSE53376"
(m, probes), = B.series_matrix(n, acc).values()
m["person"] = "P" + m.individual
m["arm"], m["condition"], m["tissue"] = "case", "obesity", "subcutaneous adipose"
m["timepoint"] = m["title"].str.extract(r"_(PRE|POST)")[0].map({"PRE": "baseline", "POST": "post-surgery"})
m["treatment"] = "bariatric surgery"
m["sex"] = "F"
H.install(n)
B.save(n, B.array_matrix(n, "GPL16686", probes), m, acc=acc, disease_class="adipose", kind="log2",
       title="Subcutaneous adipose of women before and after surgery-induced weight loss",
       notes="Time after surgery is not stated in GEO. HuGene 2.0 ST probes mapped to symbols with the UCSC hg19 refGene (RefSeq accession, else unique same-strand overlap). "
             "No response, severity, age, batch or clock time.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("both:", m.groupby("person").timepoint.nunique().eq(2).sum())
