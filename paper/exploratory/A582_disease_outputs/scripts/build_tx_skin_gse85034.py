"""Bundle: psoriasis skin before and at weeks 1, 2, 4, 16 of methotrexate or adalimumab (GSE85034, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)
import build_tx_local as L

n, acc = "tx_skin_gse85034", "GSE85034"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
x = m.title.str.extract(r"Subject (\d+) (NL|LS|WK ?\d+)(NL|LS)?")
nl = x[0].notna() & (x[1].eq("NL") | x[2].eq("NL"))
m["person"] = "S" + x[0]
m["tissue"] = np.where(nl, "skin uninvolved", "skin lesional")
m["arm"] = np.where(nl, "control", "case")
m["condition"] = "psoriasis"
wk = x[1].str.replace(" ", "")
m["timepoint"] = np.where(wk.isin(["NL", "LS"]), "baseline", wk.str.replace("WK", "week "))
m["treatment"] = m.treatment.map({"MTX": "methotrexate", "ADA": "adalimumab"})
m["severity"] = pd.to_numeric(m.pasi, errors="coerce")     # PASI of the person at that visit ('NA' for non-lesional baseline)
B.save(n, B.array_matrix(n, "GPL10558", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Psoriasis skin before and during methotrexate or adalimumab",
       notes="Local copy (sha256 in raw/downloads.json). Baseline lesional = the 'LS' sample, baseline non-lesional = 'NL'; three samples carry irregular titles "
             "(e.g. 'WK 1NL'), parsed as non-lesional where the title says NL. Duplicate person-tissue-timepoint rows, if any, come from those titles. "
             "Severity = PASI. No response label, age, sex, batch.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
