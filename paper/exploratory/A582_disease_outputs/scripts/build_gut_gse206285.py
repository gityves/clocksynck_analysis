"""Bundle: UNIFI ulcerative colitis colon biopsies at baseline, healthy controls (GSE206285)."""
import numpy as np, pandas as pd
import bundle as B

n = "gut_unifi_colon_gse206285"
(m, x), = B.series_matrix(n, "GSE206285").values()
hc = m.diagnosis == "healthy control"
m = m.assign(person=m["donor id"], tissue="colon", arm=np.where(hc, "control", "case"), condition=np.where(hc, "healthy control", "ulcerative colitis"),
             timepoint=m.visit, response=m["mucosal healing at week 8"].replace("NA", np.nan), remission_w8=m["clinical remission at week 8"].replace("NA", np.nan),
             treatment=m.treatment)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE206285", disease_class="gut", kind="log2",
       title="UNIFI UC colon biopsies at baseline (week 0), 18 healthy controls",
       notes="Baseline only (all visits are week 0), one per person. DOES NOT MEET the size rule: 18 controls and no graded severity; usable for "
             "response (mucosal healing / clinical remission at week 8; treatment arm kept as ustekinumab vs placebo). Arms differ in source: "
             "trial patients (HG-U133 Plus 2, multi-centre) vs healthy controls (HC-n), probably a different collection; no age/sex/batch in GEO.")
