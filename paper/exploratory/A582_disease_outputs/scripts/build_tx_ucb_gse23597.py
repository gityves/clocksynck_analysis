"""Bundle: ulcerative colitis colon biopsies at weeks 0, 8, 30 of infliximab 5 or 10 mg/kg or placebo (GSE23597, ACT)."""
import pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401  (keeps clock genes on multi-gene probes)

n = "tx_ucb_gse23597"
(m, probes), = B.series_matrix(n, "GSE23597").values()
m["person"] = m.subject
m["arm"], m["condition"], m["tissue"] = "case", "ulcerative colitis", "colon mucosa"
m["timepoint"] = m.time.str.replace("W0", "baseline").str.replace("W", "week ")
m["treatment"] = m.dose.map({"5mg/kg": "infliximab 5 mg/kg", "10mg/kg": "infliximab 10 mg/kg", "placebo": "placebo"})
m["response"] = m["wk8 response"].map({"Yes": "responder", "No": "non-responder"})
m["response_wk30"] = m["wk30 response"].map({"Yes": "responder", "No": "non-responder"})
B.save(n, B.array_matrix(n, "GPL570", probes), m, acc="GSE23597", disease_class="gut", kind="log2",
       title="Ulcerative colitis colon biopsies before and after infliximab (ACT trials)",
       notes="Response = GEO 'wk8 response' (ACT clinical response at week 8; the week-30 call is in column response_wk30). Placebo persons are included. "
             "No controls, severity score, age, sex, batch or clock time in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
both = set(m[m.timepoint == "baseline"].person) & set(m[m.timepoint != "baseline"].person)
print("both:", len(both), m[m.person.isin(both)].drop_duplicates("person").groupby(["treatment", "response"]).size().to_dict())
