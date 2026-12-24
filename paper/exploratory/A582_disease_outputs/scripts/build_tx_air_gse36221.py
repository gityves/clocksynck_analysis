"""Bundle: COPD bronchial biopsies at 0, 6 and 30 months of inhaled fluticasone (+/- salmeterol) or placebo (GSE36221, GLUCOLD)."""
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_air_gse36221"
(m, probes), = B.series_matrix(n, "GSE36221").values()
col = {k: c for k in ("tp", "id", "age", "trt", "sex") for c in m.columns
       if c.startswith({"tp": "time-point", "id": "patient glucold", "age": "age (", "trt": "treatment (", "sex": "gender ("}[k])}
m["person"] = m[col["id"]]
m["arm"], m["condition"], m["tissue"] = "case", "COPD", "bronchial biopsy"
m["timepoint"] = m[col["tp"]].map({"0": "baseline", "6": "month 6", "30": "month 30"})
m["treatment"] = m[col["trt"]].map({"0": "placebo 30 months", "1": "fluticasone 30 months", "2": "fluticasone + salmeterol 30 months",
                                    "3": "fluticasone 6 months then placebo"})
m["age"] = pd.to_numeric(m[col["age"]], errors="coerce")
m["sex"] = m[col["sex"]].map({"0": "F", "1": "M"})
B.save(n, B.array_matrix(n, "GPL6244", probes), m, acc="GSE36221", disease_class="airway", kind="log2",
       title="COPD bronchial biopsies before and after inhaled corticosteroid (GLUCOLD)",
       notes="Months 0, 6, 30. No response label or severity score in GEO (FEV1 is not in the series). No healthy controls. "
             "Treatment arms are as coded in GEO; fluticasone is itself a glucocorticoid acting on clock output genes (caveat for readers).")
m = pd.read_csv(B.ROOT / n / "meta.csv")
for late in ("month 6", "month 30"):
    both = set(m[m.timepoint == "baseline"].person) & set(m[m.timepoint == late].person)
    print("both baseline+", late, len(both), m[m.person.isin(both)].drop_duplicates("person").treatment.value_counts().to_dict())
