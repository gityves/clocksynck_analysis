"""Bundle: atopic dermatitis skin before and at weeks 2 and 16 of tralokinumab, with healthy skin (GSE277961, authors' counts, RNA-seq)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "tx_skin_gse277961", "GSE277961"
(m, _), = B.series_matrix(n, acc).values()
f = B.fetch(n, f"{B.GEO}/series/GSE277nnn/{acc}/suppl/{acc}_counts.csv.gz")
a = B.fetch(n, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
x = pd.read_csv(f, sep="\t", index_col=0)
x = x[m.title.to_numpy()]
x.columns = m.index
ens = pd.read_csv(a, sep="\t", dtype=str, usecols=["EnsemblGeneID", "Symbol"]).dropna().drop_duplicates("EnsemblGeneID").set_index("EnsemblGeneID").Symbol
x.index = B._symbols(ens.reindex(x.index.astype(str).str.split(".").str[0]).fillna(""))
x = B._collapse(x.T.astype("float32"), "sum")
st = m["sample type"]
m["person"] = np.where(st.eq("HC"), "ctrl_c", "c") + m["cohort number"] + "_s" + m["subject number"]
m["tissue"] = st.map({"TL": "skin lesional", "NL": "skin uninvolved", "HC": "skin healthy"})
m["arm"] = np.where(st.eq("TL"), "case", "control")
m["condition"] = np.where(st.eq("HC"), "healthy", "atopic dermatitis")
m["timepoint"] = m.timepoint.map({"0": "baseline", "2": "week 2", "16": "week 16"})
m["treatment"] = np.where(st.eq("HC"), "none", "tralokinumab")
m["batch"] = "cohort " + m["cohort number"]
B.save(n, x, m, acc=acc, disease_class="skin", kind="counts",
       title="Atopic dermatitis skin before and after tralokinumab, healthy skin",
       notes="Authors' count table (Ensembl ids mapped with the NCBI annotation). Subject numbers repeat across the two cohorts, so person = cohort + subject. Only cohort 1 "
             "has treated samples (weeks 2 and 16); cohort 2 has baseline lesional/non-lesional and 38 healthy controls. Treatment label 'tralokinumab' is from the series title; "
             "no placebo arm. No severity, response, age or sex in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both))
