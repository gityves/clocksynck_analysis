"""Why brown fat of the mouse series (Deota 2023) is left out: 24 h wave of four clock genes on the recorded hours, per tissue and feeding arm.

    python brown_fat.py      # ../output/brown_fat.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A580_outputs_calibration/scripts"), str(HERE.parents[3])]
import mouse as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

rows = []
for tissue in ("BAT", "eWAT", "iWAT", "Liver", "Muscle", "Heart", "Lung"):
    E, d = M.load("deota", tissue)
    y = E.y.rename(columns=str.upper)
    for arm, k in d.groupby("arm"):
        h = k.zt.to_numpy(float) * np.pi / 12
        X = np.c_[np.ones(len(h)), np.cos(h), np.sin(h)]
        for g in ("ARNTL" if "ARNTL" in y else "BMAL1", "DBP", "NR1D1", "PER2"):
            z = y.loc[k.index, g].to_numpy(float)
            b = np.linalg.lstsq(X, z, rcond=None)[0]
            rows.append(dict(tissue=tissue, arm=arm, gene=g, peak_zt=np.arctan2(b[2], b[1]) * 12 / np.pi % 24, amplitude=np.hypot(b[1], b[2]), r2=1 - ((z - X @ b) ** 2).sum() / ((z - z.mean()) ** 2).sum()))
r = pd.DataFrame(rows)
r.round(3).to_csv(HERE.parents[1] / "output/brown_fat.csv", index=False)
print(r.assign(brown=r.tissue == "BAT").groupby("brown").r2.agg(["min", "max"]).round(2))
