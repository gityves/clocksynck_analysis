"""Bundle: discoid and subacute cutaneous lupus skin lesions against normal skin (GSE81071; FFPE, Brainarray Entrez CDF, authors ComBat-corrected)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "dz_skin_cle_gse81071", "GSE81071"
(m, probes), = B.series_matrix(n, acc).values()
a = B.fetch(n, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
sym = pd.read_csv(a, sep="\t", dtype=str, usecols=["GeneID", "Symbol"]).set_index("GeneID").Symbol
x = probes.apply(pd.to_numeric, errors="coerce").T
x.columns = B._symbols(sym.reindex(x.columns.str.replace("_at", "", regex=False)).fillna(""))
x = B._collapse(x.astype(np.float32), "max")
h = m.title.str.extract(r"_(H\d)_(\w+?)(?:_|$)")
ctrl = m["disease state"].isin(["healthy", "Normal"])
m["person"] = m.title.str.split("_", n=1).str[1]
m["tissue"] = np.where(ctrl, "skin healthy", "skin lesion (cutaneous lupus)")
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", np.where(m["disease state"].eq("DLE"), "discoid lupus", "subacute cutaneous lupus"))
m["timepoint"] = "baseline"
m["batch"] = m.title.str.extract(r"_(H\d)_")[0]
B.save(n, x, m, acc=acc, disease_class="skin_inflamed", kind="log2",
       title="Cutaneous lupus (DLE, SCLE) skin against normal skin",
       notes="Brainarray Entrez-gene probes mapped to symbols with the NCBI annotation; authors' values are RMA + ComBat. batch = H1-H6 (title code) and is balanced across arms "
             "(3-4 controls per batch). 13 controls only (control arm below 15; no larger cutaneous lupus cohort found: GSE184989 has 4 controls). FFPE samples. "
             "Persons are the title ids (H<batch>_<number>); no age, sex or clock time in GEO. Unpaired.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(m.person.isna().sum(), m.person.nunique(), m.arm.value_counts().to_dict(), m.condition.value_counts().to_dict())
