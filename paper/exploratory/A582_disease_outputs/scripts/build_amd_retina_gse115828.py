"""Bundle: post-mortem retina by AMD grade (MGS 1-4), GSE115828."""
import numpy as np
import pandas as pd
import bundle as B

n = "amd_retina_gse115828"
(plat, (m, _)), = B.series_matrix(n, "GSE115828").items()
g = pd.to_numeric(m.mgs_level, errors="coerce")
m = m.assign(person=m.title, tissue="retina", severity=g, arm=np.where(g == 1, "control", "case"),
             condition=g.map({1: "no AMD (MGS1)", 2: "AMD MGS2", 3: "AMD MGS3", 4: "AMD MGS4"}),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.sex.map({"F": "female", "M": "male"}),
             rin=pd.to_numeric(m.rin, errors="coerce"), pmi_h=pd.to_numeric(m.pmi, errors="coerce"),
             batch=m.title.str.extract(r"^(R\d+)")[0])
m = m[g.notna()]
B.save(n, B.ncbi_counts(n, "GSE115828"), m, acc="GSE115828", disease_class="eye", kind="counts",
       title="Retina by Minnesota grading system (AMD grade)",
       notes="severity = MGS level 1-4 (1 = no AMD = control, 2-4 = case); samples without a numeric grade, or absent from NCBI counts, are dropped (515 of 523 kept). GEO gives no donor id "
             "(title holds a library code, 523 unique sample ids): each sample is its own person, so repeated or paired donors cannot be matched "
             "(the study had some donors with 2 retinas). batch = R42015 / R42016 (year code). Post-mortem; PMI and RIN in meta.")
