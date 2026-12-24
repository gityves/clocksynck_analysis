"""Bundle: asthma, airway epithelium (bronchial brushings), GSE67472 (Th2-high / Th2-low asthma and healthy)."""
import numpy as np
import pandas as pd
import bundle as B
from build_common import array_with_probe_map, entrez_symbols

n = "asthma_airway_gse67472"
(plat, (m, x)), = B.series_matrix(n, "GSE67472").items()
a = m["disease state"] == "asthma"
m = m.assign(person=m.description, tissue="airway epithelium", arm=np.where(a, "case", "control"),
             condition=np.where(a, "asthma Th2 " + m["th2 group"], "control"), age=pd.to_numeric(m.age, errors="coerce"),
             sex=m.gender, batch=m.description.str.split("-").str[0], th2=m["th2 group"])
B.save(n, array_with_probe_map(n, plat, x, entrez_symbols(n).reindex(x.index.str.replace('_at', '')).set_axis(x.index)), m, acc="GSE67472", disease_class="airway", kind="log2",
       title="Asthma (Th2 high / low) and healthy airway epithelium",
       notes="Batch = cohort prefix of the sample description. Arms are largely confounded with cohort: controls are MASTA 19, SMOKE 13, GBMC2 11; "
             "asthma is SAGE 31, MASTB 24, GBMC2 7 (only GBMC2 holds both arms). Smoking is not recorded here."
       )
