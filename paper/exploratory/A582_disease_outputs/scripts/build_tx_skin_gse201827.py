"""Bundle: psoriasis lesional / non-lesional skin at baseline, weeks 12 and 52 of secukinumab or placebo, with healthy skin (GSE201827, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse201827", "GSE201827"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
t = m.tissue
m["person"] = np.where(t.eq("Normal"), "ctrl_" + m.title.str.extract(r"(\d+)$")[0], m.subject)
m["tissue"] = t.map({"LS": "skin lesional", "NL": "skin uninvolved", "Normal": "skin healthy"})
m["arm"] = np.where(t.eq("LS"), "case", "control")
m["condition"] = np.where(t.eq("Normal"), "healthy", "psoriasis")
m["timepoint"] = m.timepoint.map({"BL": "baseline", "W12": "week 12", "W52": "week 52", "Control": "baseline"})
m["treatment"] = m.treatment.map({"Secukinumab": "secukinumab", "Placebo": "placebo", "Untreated": "none"})
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Psoriasis skin before and after secukinumab or placebo, with healthy skin (ObePso-S)",
       notes="Local copy (sha256 in raw/downloads.json). arm = case for lesional, control for own non-lesional skin and for healthy skin. Placebo persons keep the GEO label placebo at every visit (GEO does not say if they crossed over after week 12). "
             "No severity, response, age, sex or batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict(), l.groupby("person").treatment.nunique().max())
