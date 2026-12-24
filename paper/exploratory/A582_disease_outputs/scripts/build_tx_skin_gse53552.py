"""Bundle: psoriasis lesional / non-lesional skin before and at days 8, 15, 43 of brodalumab or placebo (GSE53552)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_skin_gse53552", "GSE53552"
(m, probes), = B.series_matrix(n, acc).values()
les = m.tissue.eq("lesional skin")
m["person"] = m.patient
m["tissue"] = np.where(les, "skin lesional", "skin uninvolved")
m["arm"] = np.where(les, "case", "control")
m["condition"] = "psoriasis"
m["timepoint"] = m.time.map({"pre-dose": "baseline", "day 8": "day 8", "day 15": "day 15", "day 43": "day 43"})
tr = m.treatment.replace("", np.nan)
m["treatment"] = tr.groupby(m.person).transform(lambda s: s.dropna().iloc[0] if s.notna().any() else "unknown")
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin", kind="log2",
       title="Psoriasis skin before and after brodalumab or placebo (phase 1b)",
       notes="Treatment of the baseline sample is copied from the person's post-treatment samples (blank in GEO at pre-dose). arm = control for the person's "
             "own non-lesional skin. No severity, response, age, sex or batch in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); l = m[m.tissue == "skin lesional"]
both = set(l[l.timepoint == "baseline"].person) & set(l[l.timepoint != "baseline"].person)
print("lesional both:", len(both), l[l.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
