"""Per-source and per-cancer tables from local_sources.csv (patients with >= 2 usable sites: >= 50 cancer cells per site)."""
from pathlib import Path
import pandas as pd
OUT = Path(__file__).resolve().parents[1]
df = pd.read_csv(OUT / "local_sources.csv")
COH = {"ESCA", "LUAD", "lung_mixed", "LIHC", "CESC", "KIRC", "THCA", "STAD", "PAAD"}
NOT = {"COAD", "HNSC", "BLCA", "OV"}
df["usable"] = df.usable.fillna(False).astype(bool)
df["stroma_ok"] = df.stroma_ok.fillna(False).astype(bool)
def flag(c): return "coherent" if c in COH else "not coherent" if c in NOT else "unlisted"
def per_patient(d):
    g = d.groupby(["source", "cancer", "patient", "in_pool"])
    r = g.agg(n_sites=("site", "nunique"), n_usable=("usable", "sum"), n_usable_stroma=("stroma_ok", lambda s: 0), labelled=("n_cancer", lambda s: s.notna().all())).reset_index()
    us = d[d.usable & d.stroma_ok].groupby(["source", "patient"]).site.nunique().rename("n_usable_with_stroma")
    r = r.drop(columns="n_usable_stroma").merge(us, on=["source", "patient"], how="left").fillna({"n_usable_with_stroma": 0})
    return r
p = per_patient(df)
p["ge2_usable"] = p.n_usable >= 2
p["ge2_usable_stroma"] = p.n_usable_with_stroma >= 2
p.to_csv(OUT / "local_patients.csv", index=False)
src = p.groupby(["source", "cancer"]).agg(pts_ge2_sites=("patient", "nunique"), in_pool=("in_pool", "sum"), labelled=("labelled", "all"),
                                          ge2_usable=("ge2_usable", "sum"), ge2_usable_stroma=("ge2_usable_stroma", "sum")).reset_index()
sites = df.groupby("source").site.agg(lambda s: ", ".join(sorted(set(s))[:6]) + (" ..." if s.nunique() > 6 else "")).rename("sites")
cls = df.groupby("source").site_class.agg(lambda s: "/".join(sorted(set(s)))).rename("class")
src = src.merge(sites, on="source").merge(cls, on="source")
src["a447"] = src.cancer.map(flag)
print(src.to_string())
can = p.groupby("cancer").agg(sources=("source", lambda s: ", ".join(sorted(set(s)))), pts_ge2_sites=("patient", "size"), ge2_usable=("ge2_usable", "sum"),
                              ge2_usable_stroma=("ge2_usable_stroma", "sum"), in_pool_ge2_usable=("ge2_usable", lambda s: (s & p.loc[s.index, "in_pool"]).sum())).reset_index()
can["a447"] = can.cancer.map(flag)
print(can.to_string())
src.to_csv(OUT / "local_by_source.csv", index=False); can.to_csv(OUT / "local_by_cancer.csv", index=False)
