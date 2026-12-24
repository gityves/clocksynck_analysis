"""Bundle: middle temporal gyrus, Alzheimer's and non-demented (GSE132903; Illumina HT-12)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (clock gene first on shared probes)

n = "brain_ad_gse132903"
(m, x), = B.series_matrix(n, "GSE132903").values()
age = m["expired_age (years)"]
m = m.assign(person=m.description, tissue="middle temporal gyrus", arm=np.where(m.diagnosis == "AD", "case", "control"),
             condition=m.diagnosis.map({"AD": "Alzheimer's disease", "ND": "non-demented"}), age=pd.to_numeric(age.str.replace("+", "", regex=False), errors="coerce"),
             age_top_coded=age.str.contains(r"\+").astype(int), sex=m.sex)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE132903", disease_class="neurodegeneration", kind="log2",
       title="Middle temporal gyrus: Alzheimer's (97) and non-demented (98)",
       notes="One sample per donor (id in description). Age at death, '90+' coded 90 (column age_top_coded). GEO gives no PMI, pH, RIN, ApoE, Braak or batch. "
             "Donor overlap with other series (GSE44772, GSE33000, GSE125583) cannot be checked from GEO ids; GSE132903 is a Mount Sinai/Rush-type cohort per its title "
             "format, not stated.")
