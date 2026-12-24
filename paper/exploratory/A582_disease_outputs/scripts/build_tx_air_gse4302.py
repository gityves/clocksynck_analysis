"""Bundle: asthma airway epithelial brushings before and after inhaled fluticasone (Flovent) or placebo (GSE4302)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_air_gse4302"
(m, probes), = B.series_matrix(n, "GSE4302").values()
st = m["sample type"]
sage = m.title.str.upper().str.match(r"^\d+SAGEA2?$")
num = m.title.str.extract(r"^(\d+)")[0]
m["person"] = np.where(sage, "SAGE_" + num, "other_" + m.title)
after = st.str.startswith("Asthmatic after")
m["timepoint"] = np.where(after, "week 4", "baseline")      # follow-up biopsy: after 4 weeks of treatment per Woodruff 2007 (not in GEO text)
ctrl = st.isin(["Healthy control", "Smoker"])
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = st.map({"Healthy control": "healthy", "Smoker": "healthy smoker"}).fillna("asthma")
m["tissue"] = "airway epithelial brushing"
trt = pd.Series(np.where(st.str.contains("Flovent"), "fluticasone", np.where(st.str.contains("Placebo"), "placebo", None)), index=m.index)
t_person = trt.groupby(m.person).transform(lambda s: s.dropna().iloc[0] if s.notna().any() else None)
m["treatment"] = np.where(ctrl, "none", t_person.fillna("none (baseline only)"))
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc="GSE4302", disease_class="airway", kind="log2",
       title="Asthma airway epithelial brushings before and after inhaled fluticasone or placebo",
       notes="Brushings are freshly isolated airway epithelial cells (not cultured, not sorted) and are a mixed epithelial sample, not a biopsy. Pairing: "
             "'NNSAGEA' = baseline and 'NNSAGEA2' = follow-up of the same person NN (inferred from the titles; GEO has no explicit id); treatment of the baseline "
             "sample is taken from the follow-up sample. Duration of treatment is not stated in GEO (timepoint = follow-up). Other asthmatics (GOBMUC2A etc.) "
             "have a baseline only. Controls: healthy (28) and healthy smokers (16, condition 'healthy smoker'), one sample each. No response, severity, age, sex, "
             "batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
both = set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint != "baseline"].person)
print("both:", len(both), c[c.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
