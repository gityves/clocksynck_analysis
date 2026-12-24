"""Absolute gene levels (median CPM in the prefrontal cortex of GSE68719) for the two bundles of log ratios, which carry none."""
import pandas as pd
from bundle import ROOT
x = pd.read_parquet(ROOT / "brain_pd_gse68719" / "expr.parquet")
cpm = (x.T / x.sum(axis=1) * 1e6).T.median(axis=0)
for b in ("brain_hbtrc_gse44772", "brain_pfc_gse33000"):
    cpm.rename("cpm").to_csv(ROOT / b / "level.csv")
    print(b, int((cpm >= 1).sum()), "genes at 1 CPM or more")
