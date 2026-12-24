"""Bundle: psoriasis skin before and at weeks 4, 12 of brodalumab (Japanese patients), with healthy skin (GSE268958, authors' counts, RNA-seq)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "tx_skin_gse268958", "GSE268958"
(m, _), = B.series_matrix(n, acc).values()
f = B.fetch(n, f"{B.GEO}/series/GSE268nnn/{acc}/suppl/{acc}_raw_counts.tsv.gz")
a = B.fetch(n, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
x = pd.read_csv(f, sep=r"\s+", index_col=0)
sid = m.title.str.extract(r"^(X\d+)")[0]
x = x[sid.to_numpy()]
x.columns = m.index
ens = pd.read_csv(a, sep="\t", dtype=str, usecols=["EnsemblGeneID", "Symbol"]).dropna().drop_duplicates("EnsemblGeneID").set_index("EnsemblGeneID").Symbol
x.index = B._symbols(ens.reindex(x.index.str.split(".").str[0]).fillna(""))
x = B._collapse(x.T.astype("float32"), "sum")
ctrl = m.condition.eq("Healthy")
nl = m.tissue.eq("non-lesional skin")
m["person"] = np.where(ctrl, "ctrl_" + m.subjectid, m.subjectid)
m["tissue"] = np.where(ctrl, "skin healthy", np.where(nl, "skin uninvolved", "skin lesional"))
m["arm"] = np.where(ctrl | nl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", "psoriasis")
m["timepoint"] = m.timepoint.map({"BL": "baseline", "W4": "week 4", "W12": "week 12", "Control": "baseline"})
m["treatment"] = np.where(ctrl, "none", "brodalumab")
m["sex"] = m.gender.map({"male": "M", "female": "F"})
B.save(n, x, m, acc=acc, disease_class="skin", kind="counts",
       title="Psoriasis skin before and after brodalumab in Japanese patients, healthy skin (ESPRTI)",
       notes="Authors' raw count table (Ensembl ids mapped to symbols with the NCBI annotation); sample columns 'X<n>' matched to GEO titles. arm = control for own non-lesional skin "
             "and for healthy skin. No placebo arm. No severity, response, age or batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both))
