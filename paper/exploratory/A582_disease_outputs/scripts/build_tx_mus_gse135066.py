"""Bundle: vastus lateralis before and 2, 12, 24, 52 weeks after metabolic surgery, with lean controls (GSE135066, expression array part)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n, acc = "tx_mus_gse135066", "GSE135066"
(m, probes) = B.series_matrix(n, acc)["GPL26966"]        # the series is a super-series; this is its expression-array part
x = m.title.str.extract(r"^(?:BAR-)?([A-Z]{2}\d+)_")
ctrl = m.group.eq("Control")
m["person"] = np.where(ctrl, "ctrl_" + m.title.str.replace("BAR-", "").str.replace("_", ""), x[0])
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "lean/non-surgical control", "obesity")
m["tissue"] = "skeletal muscle (vastus lateralis)"
tp = m["time point"].str.lower()
m["timepoint"] = np.where(tp.str.startswith(("before", "no ")), "baseline", "week " + tp.str.extract(r"^(\d+)")[0].fillna(""))
m["treatment"] = np.where(ctrl, "none", "metabolic surgery")
B.save(n, B.array_matrix(n, "GPL26966", probes), m, acc=acc, disease_class="muscle", kind="log2",
       title="Vastus lateralis before and after metabolic surgery (weeks 2, 12, 24, 52), lean controls",
       notes="Only the expression-array samples (GPL26966, 88) of this super-series are used; its methylation arrays are ignored. Person = two letters + number in the title (e.g. DN39; titles come as BAR-DN39_T0 or DN39_12w). "
             "Time points are not complete for every person (baseline 17, w2 16, w12 16, w24 16, w52 16). The control group is described as 'lean controls' in the sample "
             "description. Surgery type (bypass or sleeve) is not stated per sample in GEO. Muscle biopsies were taken under insulin clamp conditions in the source study "
             "(check the paper). No response, age, sex, batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
for t in ("week 2", "week 12", "week 24", "week 52"):
    print("baseline+", t, len(set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint == t].person)))
