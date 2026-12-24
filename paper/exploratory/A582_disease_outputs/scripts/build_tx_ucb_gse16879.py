"""Bundle: UC and Crohn's colon / ileum biopsies before and 4-6 weeks after first infliximab (GSE16879, Arijs 2009)."""
import numpy as np
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_ucb_gse16879"
(m, probes), = B.series_matrix(n, "GSE16879").values()
ctrl = m.disease.eq("Control")
m["person"] = np.where(ctrl, "ctrl_" + m.title, m.title.str.replace(r"_(before|after)T$", "", regex=True))
m["arm"] = np.where(ctrl, "control", "case")
m["condition"] = m.disease.map({"UC": "ulcerative colitis", "CD": "Crohn's disease", "Control": "healthy"})
m["tissue"] = m.tissue.str.lower().map({"colon": "colon mucosa", "ileum": "ileum mucosa"})
m["timepoint"] = np.where(ctrl, "baseline", np.where(m["before or after first infliximab treatment"].str.startswith("Before"), "baseline", "week 4-6"))
m["treatment"] = np.where(ctrl, "none", "infliximab")
m["response"] = np.where(ctrl, np.nan, m["response to infliximab"].map({"Yes": "responder", "No": "non-responder"}))
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc="GSE16879", disease_class="gut", kind="log2",
       title="UC and Crohn's colon/ileum biopsies before and after first infliximab",
       notes="Response = authors' 'response to infliximab' (endoscopic and histologic mucosal healing 4-6 weeks after first infusion). Person = title id without "
             "_beforeT/_afterT; ids are numbered within group (UCR, UCNR, CDcR, CDcNR, CDiR, CDiNR) so colon CD and ileal CD are different persons "
             "(not verifiable as same or different people). Controls: CO1-6 colon, IL1-6 ileum, one biopsy each. No age/sex/batch/clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv"); c = m[m.arm == "case"]
both = set(c[c.timepoint == "baseline"].person) & set(c[c.timepoint != "baseline"].person)
print("both:", len(both), c[c.person.isin(both)].drop_duplicates("person").groupby(["condition", "tissue", "response"]).size().to_dict())
