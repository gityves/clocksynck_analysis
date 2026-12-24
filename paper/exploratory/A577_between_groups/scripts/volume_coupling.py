"""A577, POST HOC: the volume-coupling relation of Figure 3 on the organs that meet both pattern conditions, and in sheep on
those that pass LR' alone (2026-12-24: the human reference does not fit sheep). output/volume_coupling.csv"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "manuscript/figures"))
import figdata as D  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

OUT = HERE.parents[1] / "output"
new = pd.read_csv(OUT / "animals_atlases.csv")
label = {s: new[new.source == s].set_index("compartment").label for s in ("sheep", "mouse")}
g = pd.read_csv(OUT / "groups.csv")
label["human"] = g[g.group == "fast"].set_index("tissue").V3
tables, periphery = D.species_tables()
rows = []
for s in ("human", "sheep", "mouse"):
    t, per = tables[s], list(periphery[s])
    lab = label[s].reindex(per)
    print(s, lab.value_counts(dropna=False).to_dict(), "not clock:", list(lab.index[lab != "clock"]))
    print("  median coupling by label", t.loc[per].groupby(lab.fillna("unread")).coupling.median().round(3).to_dict())
    sets = [("all", per), ("clock only", list(lab.index[lab == "clock"]))]
    if s == "sheep":
        sets.append(("LR' alone", list(lab.index[lab != "no pattern"])))
        print("  no pattern:", list(lab.index[lab == "no pattern"]))
    for which, use in sets:
        r = spearmanr(t.loc[use, "own_amplitude"], t.loc[use, "coupling"])
        c = D.rho_distribution(s, use)
        q = c.groupby("family").rho.quantile(0.95)
        rows.append(dict(species=s, organs=which, n=len(use), rho=r.statistic, p=r.pvalue, **{f"q95_{k}": v for k, v in q.items() if k in ("matched", "responsive")}))
d = pd.DataFrame(rows)
d.to_csv(OUT / "volume_coupling.csv", index=False)
print(d.round(3).to_string())
