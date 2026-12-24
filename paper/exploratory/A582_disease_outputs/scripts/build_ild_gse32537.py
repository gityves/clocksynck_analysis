"""Bundle: interstitial lung disease (IPF/UIP, NSIP, ...) and control lungs, GSE32537 (LGRC / LTRC, Affymetrix Gene ST)."""
import numpy as np
import pandas as pd
import bundle as B

n = "ild_lung_gse32537"
(plat, (m, x)), = B.series_matrix(n, "GSE32537").items()
num = lambda c: pd.to_numeric(m[c], errors="coerce")
ctl = m["final diagnosis"] == "control"
m = m.assign(person=m.title, tissue="lung", arm=np.where(ctl, "control", "case"), condition=m["final diagnosis"],
             age=num("age"), sex=m.gender.str.lower(), batch=m.repository + "/" + m.preservative,
             fvc_pct=num("fvc pre-bronchodilator % predicted"), dlco_pct=num("dlco % predicted"), rin=num("rin"),
             smoking=m["smoking status"].replace({"--": np.nan}), pack_years=num("pack years"), lung_region=m["tissue source"])
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE32537", disease_class="lung_fibrosis", kind="log2",
       title="Interstitial lung disease and control lungs (LGRC)",
       notes="No graded severity (FVC and DLCO % predicted kept as columns). Arms differ in source: all 50 controls are IIAM/NJH (donor lungs, frozen) while the 167 cases are LTRC (133 frozen, 34 RNAlater); arms share no repository. Matrix holds only ~9000 genes (series-matrix filter). "
             "batch = repository/preservative. Condition = final diagnosis (IPF/UIP 119, NSIP, "
             "UF, RB-ILD, DIP, COP). One sample per person.")
