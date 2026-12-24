"""Bundle: four brain regions, control / asymptomatic AD / AD (GSE118553; Illumina HT-12)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "brain_ad_gse118553"
(m, x), = B.series_matrix(n, "GSE118553").values()
st = m["disease state"]
m = m.assign(person="subj_" + m.individual.str.extract(r"(\d+)")[0], tissue=m.tissue.str.replace("_", " "), arm=pd.Series(np.where(st == "AD", "case", np.where(st == "control", "control", None)), index=m.index),
             condition=st.map({"AD": "Alzheimer's disease", "AsymAD": "asymptomatic AD", "control": "control"}), age=pd.to_numeric(m.age, errors="coerce"), sex=m.gender.str.lower())
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE118553", disease_class="neurodegeneration", kind="log2",
       title="Temporal, entorhinal, frontal cortex and cerebellum: control, asymptomatic AD, AD",
       notes="Same donor over regions (individual 'Subject n'). Asymptomatic AD (AsymAD) keeps arm NaN, condition named. Brains from the Banner Sun Health Research Institute "
             "(per authors' cohort); no PMI, pH, RIN, ApoE, Braak or batch in GEO; age is as at death (check top-coding).")
