"""Bundle: early RA synovial biopsies before and 12 weeks after tocilizumab or methotrexate (GSE45867)."""
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_joint_gse45867", "GSE45867"
(m, probes), = B.series_matrix(n, acc).values()
x = m.title.str.extract(r"(prior|after) to (\w+) therapy, repl (\d+)")
m["person"] = x[1].str[:3].str.upper() + "_" + x[2]
m["arm"], m["condition"], m["tissue"] = "case", "early rheumatoid arthritis", "synovium"
m["timepoint"] = x[0].map({"prior": "baseline", "after": "week 12"})
m["treatment"] = x[1].map({"Tocilizumab": "tocilizumab 8 mg/kg q4w", "Methotrexate": "methotrexate 15 mg weekly"})
m["severity"] = pd.to_numeric(m["disease activity score (das)-28crp"], errors="coerce")   # DAS28-CRP at that biopsy
m["age"] = pd.to_numeric(m.age, errors="coerce")
m["sex"] = m.gender
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc=acc, disease_class="joint", kind="log2",
       title="Early rheumatoid arthritis synovium before and 12 weeks after tocilizumab or methotrexate",
       notes="Person = drug + 'repl N' of the titles (pairs before/after share N within a drug; TOC_ and MET_ ids). Responders by SDAI remission are defined in the paper "
             "but not given per person in GEO: no response column (derive from the DAS28-CRP severity column only as a proxy, not the study's definition). "
             "No controls, batch or clock time. WARNING: the series matrix is already gene-centred (mean level of every clock gene is about 0), so absolute levels are lost; the quantile of values is not comparable between genes.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("both:", m.groupby("person").timepoint.nunique().eq(2).sum(), m.drop_duplicates("person").treatment.value_counts().to_dict())
