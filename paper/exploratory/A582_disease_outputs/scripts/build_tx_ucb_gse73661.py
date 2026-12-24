"""Bundle: ulcerative colitis colon biopsies before/after infliximab or vedolizumab (GSE73661, Arijs 2018)."""
import re
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_ucb_gse73661"
(m, probes), = B.series_matrix(n, "GSE73661").values()
code = m["induction therapy_maintenance therapy"]
num = m["study individual number"]
ctrl = code.eq("CO")
m["person"] = np.where(ctrl, "ctrl_" + num, np.where(code.eq("IFX"), "IFX_", "VDZ_") + num)
wk = m["week (w)"].str.replace("W4_W6", "W4-6")
m["timepoint"] = np.where(ctrl, "baseline", np.where(wk.eq("W0"), "baseline", "week " + wk.str[1:]))
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = np.where(ctrl, "healthy", "ulcerative colitis")
m["tissue"] = "colon mucosa"
m["severity"] = pd.to_numeric(m["mayo endoscopic subscore"], errors="coerce")   # endoscopic Mayo subscore at each biopsy
tr = {"IFX": "infliximab", "vdz4w": "vedolizumab q4w", "vdz_vdz4w": "vedolizumab induction then q4w", "vdz_vdz8w": "vedolizumab induction then q8w",
      "vdz_plac": "vedolizumab induction then placebo", "plac_plac": "placebo", "CO": "none"}
m["treatment"] = code.map(tr)
r = m.title.str.extract(r"UC (NR|R) W")[0].map({"R": "responder", "NR": "non-responder"})
m["response"] = r.groupby(m.person).transform(lambda s: s.dropna().iloc[0] if s.notna().any() else np.nan).where(~ctrl)
m["batch"] = m.title.str.extract(r"^(Bp\d+)")[0].str[:2]
B.save(n, B.array_matrix(n, "GPL6244", probes), m, acc="GSE73661", disease_class="gut", kind="log2",
       title="Ulcerative colitis colon biopsies before and after infliximab or vedolizumab",
       notes="Response (R/NR) from the authors' sample titles at the post-treatment biopsy, copied to the baseline biopsy of the same person; "
             "R biopsies have endoscopic Mayo 0-1, NR 2-3 (checked in the severity column). Infliximab W4-6, vedolizumab W12 (some persons also W52). "
             "Persons are keyed by treatment group + study individual number. No age/sex/clock time in GEO. batch = title prefix digits (weak proxy).")
m = pd.read_csv(B.ROOT / n / "meta.csv")
c = m[m.arm == "case"]
base = set(c[c.timepoint == "baseline"].person); post = set(c[c.timepoint != "baseline"].person)
print("both:", len(base & post), c[c.person.isin(base & post)].drop_duplicates("person").groupby(["treatment","response"], dropna=False).size().to_dict())
print(c.timepoint.value_counts().to_dict())
