"""Bundle: early RA synovial biopsies before and 6 months after triple DMARD therapy (GSE97165, RNA-seq)."""
import pandas as pd
import bundle as B

n, acc = "tx_joint_gse97165", "GSE97165"
(m, _), = B.series_matrix(n, acc).values()
m["person"] = m["subject number"]
m["arm"], m["condition"], m["tissue"] = "case", "early rheumatoid arthritis", "synovium"
m["timepoint"] = m["time point"].map({"Baseline": "baseline", "6 mo tDMARD": "month 6"})
m["treatment"] = "triple DMARD (methotrexate, sulfasalazine, hydroxychloroquine)"
m["age"] = pd.to_numeric(m.age.replace("", pd.NA), errors="coerce")
m["age"] = m.groupby("person").age.transform("max")     # age is given on the baseline sample only
m["sex"] = m.sex
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="joint", kind="counts",
       title="Early RA synovial biopsies before and 6 months after triple DMARD therapy",
       notes="Drug names in treatment are the usual triple therapy (not stated per sample in GEO). All persons ACPA positive. No response, severity, controls, batch or clock time "
             "in GEO; disease duration in weeks in column 'disease duration in weeks' (baseline only).")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("both:", m.groupby("person").timepoint.nunique().eq(2).sum())
