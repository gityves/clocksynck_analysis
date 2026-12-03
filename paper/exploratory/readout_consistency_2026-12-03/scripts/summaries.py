"""Summaries of existing outputs (no data read): naive compression slope per host (`host_blocks_tissues.csv`), compression
in the earlier clocksync synthetic replication without a common component (memo `sim_q4_base.csv`, generating truth),
and relative-amplitude recovery under models A and B (`common_factor_tissues.csv`).

    summaries.py   -> output/summaries.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
ROOT = HERE.parents[3]
W = 2 * np.pi / 24
rows = []
R = pd.read_csv(OUT / "host_blocks_tissues.csv")
for (d, h), x in R.groupby(["design", "host"]):
    rows.append(dict(item="naive compression slope (error on timed offset)", design=d, setting=f"host {h}",
                     value=np.polyfit(x.truth_offset_h, x.offset_err_h, 1)[0], spread=np.nan))
T = pd.read_csv(ROOT / "paper/exploratory/A459_waveform_ellipse/output/timed/tissues.csv", index_col=0)
z = T.z_abs * np.exp(1j * T.z_arg_h * W)
a = np.angle(z * np.exp(-1j * np.angle(np.mean(np.exp(1j * np.angle(z))))))
tr = pd.Series((a - a.mean()) / W, index=T.index)
E = pd.read_csv(ROOT / "paper/exploratory/waveform_shape_memo_2026-12-03/output/sim_q4_base.csv")
for d, e in E.groupby("design"):
    sl = []
    for _, g in e.groupby(["pop", "draw"]):
        t = tr.loc[g.tissue] - tr.loc[g.tissue].mean()
        sl.append(np.polyfit(t.to_numpy(), g.err.to_numpy(), 1)[0])
    rows.append(dict(item="compression slope, clocksync synthetic (A459 ellipses, no common component, exact truth)",
                     design=d, setting="mean over 18 fits (spread: SD)", value=np.mean(sl), spread=np.std(sl)))
C = pd.read_csv(OUT / "common_factor_tissues.csv")
for (d, m), x in C.groupby(["design", "model"]):
    e = x.log2_amp - x.truth_log2_amp
    rows.append(dict(item="median |log2 relative-amplitude error|", design=d, setting=f"model {m}", value=e.abs().median(), spread=np.nan))
    rows.append(dict(item="slope of log2 amplitude on timed log2 amplitude", design=d, setting=f"model {m}",
                     value=np.polyfit(x.truth_log2_amp, x.log2_amp, 1)[0], spread=np.nan))
S = pd.DataFrame(rows)
S.to_csv(OUT / "summaries.csv", index=False)
print(S.round(3).to_string(index=False))
