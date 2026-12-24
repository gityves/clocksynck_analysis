"""Bundle: hypertrophic cardiomyopathy myectomy samples against non-failing donor hearts (GSE36961; Illumina HT-12)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "heart_hcm_gse36961"
(m, x), = B.series_matrix(n, "GSE36961").values()
case = m["sample type"] == "case"
m = m.assign(person=m.title.str.replace(r"\s*\(mRNA\)", "", regex=True), tissue="cardiac (septal myectomy / donor ventricle)", arm=np.where(case, "case", "control"),
             condition=np.where(case, "hypertrophic cardiomyopathy", "non-failing donor"), age=pd.to_numeric(m["age (yrs)"], errors="coerce"), sex=m.sex)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE36961", disease_class="cardiomyopathy", kind="log2",
       title="Hypertrophic cardiomyopathy septal myectomy (106) and donor hearts (39)",
       notes="Cases (surgical myectomy tissue) and controls (non-failing donor hearts, as labelled "control" in GEO) come from different collections, so arm is confounded with "
             "source/handling. One sample per person (id from title; 'mRNA' tag only). No batch in GEO. Age and sex given; ages include children.")
