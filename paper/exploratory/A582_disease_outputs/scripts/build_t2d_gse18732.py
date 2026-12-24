"""Bundle: vastus lateralis muscle, normal / glucose intolerant / type 2 diabetic men and women (GSE18732, EUGENE2)."""
import numpy as np, pandas as pd
import gzip, re
import bundle as B

GTF = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference/gencode.v46.basic.annotation.gtf.gz"


def _enst_symbols(name, gpl):
    """GPL9486 probes are Ensembl transcripts (ENSTnnn_at): map to symbols through the local GENCODE v46 annotation."""
    t = B.fetch(name, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=data", f"{gpl}_table.txt")
    ids = [l.split("\t")[0] for l in t.read_text(errors="replace").partition("!platform_table_begin\n")[2].splitlines()[1:]]
    tx = {}
    for line in gzip.open(GTF, "rt"):
        if "\ttranscript\t" in line:
            a = re.search(r'transcript_id "(ENST\d+)\.?\d*".*gene_name "([^"]+)"', line)
            if a:
                tx[a.group(1)] = a.group(2)
    return pd.Series({i: tx.get(i.split("_")[0].split(".")[0], "") for i in ids})


B.platform_symbols = _enst_symbols

n = "t2d_muscle_gse18732"
(m, x), = B.series_matrix(n, "GSE18732").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
grp = m.title.str.split("_").str[1]
m = m.assign(person="muscle_" + m.title.str.split("_").str[-1], tissue="skeletal muscle (vastus lateralis)",
             arm=np.where(grp == "normal", "control", "case"), condition=grp.map({"normal": "normal glucose", "glucoseIntolerant": "glucose intolerant", "diabetic": "type 2 diabetes"}),
             severity=g("glycemiagroup"), glycemiagroup=g("glycemiagroup"), age=g("age"), bmi=g("bmi"), obesity=g("obesity"))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE18732", disease_class="type2diabetes", kind="log2",
       title="Skeletal muscle in normal, glucose intolerant and diabetic subjects",
       notes="One biopsy per person (ids from titles). condition/arm from the title group; the GEO glycemiagroup column (1/2/3) does not agree with the title "
             "group counts (60/12/46 vs 47/26/45), so severity = glycemiagroup is a graded alternative to check. EUGENE2 recruited people at risk "
             "(relatives of T2D patients), so controls are not unselected. Probes are Ensembl transcripts (custom CDF), mapped to symbols with GENCODE v46 (older transcript ids may drop). Sex and batch not given.")
