"""Bundle: muscle biopsies, sarcopenia, three cohorts (GSE111016 Singapore-type sss, GSE111010 jss, GSE111006 hss; one bundle, batch = cohort)."""
import numpy as np
import pandas as pd
import bundle as B

n = "sarcopenia_muscle_gse111016"
metas, xs = [], []
for acc in ["GSE111016", "GSE111010", "GSE111006"]:
    (plat, (m, _)), = B.series_matrix(n, acc).items()
    cohort = m.title.str.extract(r"\[(\w+)\]")[0]
    m = m.assign(person=acc + "_" + m.description, batch=cohort + "/" + acc, cohort=cohort)
    metas.append(m)
    xs.append(B.ncbi_counts(n, acc))
m = pd.concat(metas)
x = pd.concat(xs)
x = x.loc[:, x.notna().all()]
yes = m["sarcopenia status"] == "yes"
m = m.assign(tissue="skeletal muscle", arm=np.where(yes, "case", "control"),
             condition=np.where(yes, "sarcopenia", "control"), age=pd.to_numeric(m["age (yr)"], errors="coerce"),
             low_muscle_mass=m["low muscle mass"], low_strength_or_performance=m["low muscle strength and/or low physical performance"])
B.save(n, x, m, acc="GSE111016+GSE111010+GSE111006", disease_class="muscle", kind="counts",
       title="Skeletal muscle biopsies, sarcopenia, three cohorts",
       notes="Three GEO series (one per cohort: sss, jss, hss) joined; batch = cohort/series, and arm is strongly confounded with cohort "
             "(sarcopenia yes: 20 of 40, 9 of 39, 4 of 40). Only samples with NCBI counts kept. No sex column in GEO. "
             "Muscle site not stated in GEO.")
