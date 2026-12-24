"""Bundle: alopecia areata scalp skin, lesional and own non-lesional against normal controls (GSE68801, local copy)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401
import build_tx_local as L

n, acc = "dz_skin_aa_gse68801", "GSE68801"
L.seed(n, acc)
(m, probes), = B.series_matrix(n, acc).values()
st = m["skintype (l=lesional, nl=nonlesional, nc=normal control)"]
m["person"] = m["patient id"]
m["tissue"] = st.map({"L": "scalp lesional", "NL": "scalp uninvolved", "NC": "scalp healthy"})
m["arm"] = np.where(st.eq("L"), "case", "control")
m["condition"] = np.where(st.eq("NC"), "healthy", "alopecia areata")
m["timepoint"] = "baseline"
m["subtype"] = m["disease status"]          # AAP patchy, AT totalis, AU universalis, AAP.T (not defined in GEO)
m["sex"], m["age"] = m.gender, pd.to_numeric(m.age, errors="coerce")
m["batch"] = m["microarray batch"]
m["site"] = m["registry site"]
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="skin_inflamed", kind="log2",
       title="Alopecia areata scalp biopsies against normal controls (registry)",
       notes="Local copy. arm control = own non-lesional scalp (26 persons) and normal controls (36, 'NC'). Cases and controls come from one study with 4 registry sites; "
             "check site and microarray batch against arm (column 'site', 'batch', 'dataset'). subtype AAP.T is not defined in GEO (kept as a stratum, unknown meaning). "
             "No treatment status in GEO. Lesional-only persons: AT and AU have no non-lesional sample.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print(pd.crosstab(m.arm, m.site).to_string()); print(pd.crosstab(m.tissue, m.batch).to_string())
print("persons with L and NL:", m.groupby("person").tissue.nunique().eq(2).sum())
