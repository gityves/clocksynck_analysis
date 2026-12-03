"""Organ-group summary of A459's per-tissue benchmark bias (existing aggregate output; no data read): mean observed and
first-order predicted offset bias of brain regions, testis, whole blood and the other tissues, and the correlation
without brain, testis and blood, in each benchmark cell.

    q4_observed_groups.py   -> output/q4_observed_groups.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[4]
B = pd.read_csv(ROOT / "paper/exploratory/A459_waveform_ellipse/output/timed/bias.csv", index_col=0)
rows = []
for (n, design), b in B.groupby(["n", "design"]):
    brain = b.index.str.startswith("Brain")
    rest = ~brain & ~b.index.isin(["Testis", "Whole Blood"])
    rows.append(dict(n=n, design=design, n_tissues=len(b), brain_obs=b.obs_offset_h[brain].mean(),
                     brain_pred=b.pred_offset_h[brain].mean(), nonbrain_obs=b.obs_offset_h[~brain].mean(),
                     nonbrain_pred=b.pred_offset_h[~brain].mean(),
                     split_obs=b.obs_offset_h[brain].mean() - b.obs_offset_h[~brain].mean(),
                     testis_obs=b.obs_offset_h["Testis"], blood_obs=b.obs_offset_h["Whole Blood"],
                     r_all=np.corrcoef(b.obs_offset_h, b.pred_offset_h)[0, 1],
                     r_rest=np.corrcoef(b.obs_offset_h[rest], b.pred_offset_h[rest])[0, 1], n_rest=int(rest.sum())))
out = pd.DataFrame(rows)
out.to_csv(Path(__file__).resolve().parents[1] / "output" / "q4_observed_groups.csv", index=False)
print(out.round(3).to_string(index=False))
