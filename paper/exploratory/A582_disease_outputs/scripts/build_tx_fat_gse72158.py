"""Bundle: subcutaneous adipose before and one year after bariatric surgery, 42 persons (GSE72158)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_fat_gse72158", "GSE72158"
(m, probes), = B.series_matrix(n, acc).values()
m["person"] = m["subject id"]
m["arm"], m["condition"], m["tissue"] = "case", "obesity", "subcutaneous adipose"
m["timepoint"] = m["time point"].map({"0 days": "baseline", "1 year": "year 1"})
m["treatment"] = "bariatric surgery"
B.save(n, B.array_matrix(n, "GPL10558", probes), m, acc=acc, disease_class="adipose", kind="log2",
       title="Subcutaneous adipose before and one year after bariatric surgery",
       notes="Person = GEO 'subject id'. No sex, age, response, severity, batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("both:", m.groupby("person").timepoint.nunique().eq(2).sum())
