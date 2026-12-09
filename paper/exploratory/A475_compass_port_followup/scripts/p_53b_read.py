"""A475 row 5.3b: read the per-cancer compass tables (output/p53b/<cancer>/pattern.csv): patient-weighted pooled C per
class (A447 rule: weights = patients; classes enter with >= 10 patients), cancers above both gene-set 95th percentiles
(`beats_gene_sets`, clock-shaped), compared with the A447 matrix (`a447/score/matrix.csv`, readout 14)."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
O = HERE.parent / "output"
A = HERE.parents[1] / "A401_cancer_timekeeping/output/a447/score"
NAME = {"tumour:malignant": "cancer_cells", "tumour:fibroblast": "fibroblast", "tumour:endothelial": "endothelial",
        "tumour:mural": "mural", "tumour:myeloid": "myeloid", "tumour:T_NK": "T_NK", "tumour:B_plasma": "B_plasma"}
rows = []
for d in sorted((O / "p53b").iterdir()):
    if (d / "pattern.csv").exists():
        p = pd.read_csv(d / "pattern.csv")
        p["cancer"] = d.name
        rows.append(p)
P = pd.concat(rows)
P["unit"] = P.compartment.map(NAME)
P = P[(P.n >= 10) & P.unit.notna()]
M = pd.read_csv(A / "matrix.csv")
M = M[M.readout.astype(str) == "14"][["cancer", "unit", "n", "C", "clock_specific"]].rename(columns=dict(n="n_old", C="C_old",
                                                                                         clock_specific="beats_old"))
X = P.merge(M, on=["cancer", "unit"], how="outer")
X.to_csv(O / "p53b_per_cancer.csv", index=False)
T = pd.read_csv(A / "tests.csv")
T = T[T.readout == "14"].set_index("unit")
out = []
for u, g in X.groupby("unit"):
    n = g.dropna(subset=["C"])
    o = g.dropna(subset=["C_old"])
    beats = int(((n.pattern == "clock-shaped") & n.beats_gene_sets.fillna(False).astype(bool)).sum())
    out.append(dict(unit=u, cancers_new=len(n), cancers_old=len(o), patients_new=int(n.n.sum()),
                    C_new=float(np.average(n.C, weights=n.n)), C_old_pooled=float(T.loc[u, "C"]),
                    C_old_recomputed=float(np.average(o.C_old, weights=o.n_old)) if len(o) else np.nan,
                    beats_new=beats, beats_old=int(o.beats_old.fillna(False).sum()),
                    max_abs_dC=float((g.C - g.C_old).abs().max()), median_abs_dC=float((g.C - g.C_old).abs().median())))
R = pd.DataFrame(out)
R.to_csv(O / "p53b_pooled.csv", index=False)
print(R.round(3).to_string())
