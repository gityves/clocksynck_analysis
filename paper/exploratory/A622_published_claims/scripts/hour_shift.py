"""A622, shown beside the tests: by how much does the level of a clock gene change when patients are biopsied 1, 2 or 3 h earlier or later than the comparison people?

    python hour_shift.py      # ../output/hour_shift.csv (per gene), hour_shift_D.csv (level change D of `levels.py`, in the units of its 120 cohorts)

Healthy amplitudes a (natural log) of the GTEx waveform. Two hours d apart differ by at most 2 a sin(pi d / 24), on average over the day by that over sqrt(2)."""
import pickle

import levels as V
import numpy as np
import pandas as pd

w = V.C.CLOCK
a = pd.Series(np.asarray(w.amp, float), index=list(w.genes))
R = pickle.load(open(V.OUT / "levels.pkl", "rb"))
sd = pd.DataFrame({r["name"]: pd.Series(np.abs(r["raw"] / r["d"]), index=r["genes"]) for r in R}).reindex(a.index)          # spread between persons, per gene and cohort
step = {h: 2 * np.sin(np.pi * h / 24) for h in (1, 2, 3)}
T = pd.DataFrame({"gene": a.index, "amplitude_log": a.to_numpy(), "sd_between_persons": sd.median(axis=1).to_numpy()} | {f"most_percent_{h}h": 100 * (np.exp(a.to_numpy() * s) - 1) for h, s in step.items()})
T.sort_values("amplitude_log", ascending=False).to_csv(V.OUT / "hour_shift.csv", index=False)
D = pd.DataFrame([dict(hours_apart=h, D_median_cohort=np.sqrt(((sd.rdiv(a, axis=0) * s) ** 2 / 2).mean()).median(), D_low=np.sqrt(((sd.rdiv(a, axis=0) * s) ** 2 / 2).mean()).quantile(.1), D_high=np.sqrt(((sd.rdiv(a, axis=0) * s) ** 2 / 2).mean()).quantile(.9)) for h, s in step.items()])
D.to_csv(V.OUT / "hour_shift_D.csv", index=False)
print(T.sort_values("amplitude_log", ascending=False).round(2).to_string(index=False), "\n", D.round(2).to_string(index=False))
