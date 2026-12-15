"""A498 post hoc E 3 (2026-12-15, user question): does the leak of non-clock patient axes into the clock state (posthoc_geometry)
touch A486?  Cross-half signed coherence C_x of the cancer clock genes (a486.c_cross) with the top 0 / 1 / 3 principal
components of non-clock expression removed from both halves.  -> output/posthoc/cx_pcs.csv (descriptive, no null)."""
import sys
import warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "A486_cell_synchrony/scripts"))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import a498 as A
import a486 as S
halves, _ = A.M.load_halves()
rows=[]
for c,h in sorted(halves.items()):
    cA,cB = h.counts(A.universe(h))
    yS = h.R @ np.log((cA+cB+0.5)/(h.dA+h.dB)[:,None]); yS=(yS-yS.mean(0))/(yS.std(0)+1e-9)
    U = np.linalg.svd(yS,full_matrices=False)[0]
    yA,yB = h.y(*h.counts(A.BASE.genes))
    r=dict(cancer=c,n=h.n)
    for K in (0,1,3):
        if K:
            Z=U[:,:K]; Hm=Z@np.linalg.pinv(Z); a,b=yA-Hm@yA,yB-Hm@yB
        else: a,b=yA,yB
        r[f"Cx_pc{K}"]=S.c_cross(a,b,A.BASE)
    rows.append(r)
d = pd.DataFrame(rows)
d.loc[len(d)] = dict(cancer="pooled_n_weighted", n=d.n.sum(), **{f"Cx_pc{K}": np.average(d[f"Cx_pc{K}"], weights=d.n) for K in (0, 1, 3)})
d.to_csv(A.OUT / "posthoc/cx_pcs.csv", index=False)
print(d.round(3).to_string(index=False))
