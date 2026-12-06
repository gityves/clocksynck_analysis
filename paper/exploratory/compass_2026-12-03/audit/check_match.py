"""Audit, covariate matching (compass `match`): is the matched set reproducible across Python sessions?

`match` draws candidates from a Python set of donor-id strings; with categorical covariates only, every candidate
in the same category is at distance 0 and `idxmin` keeps the first in set-iteration order, which for strings depends
on the per-process hash seed (PYTHONHASHSEED). Constructed donor table (no data): 20 cases, 60 controls, sex and
death type as categories; the matched controls are printed as a fingerprint per session.

    for s in 1 2 3; do PYTHONHASHSEED=$s python check_match.py; done   ->  output/match_sessions.txt (appended)
"""

import hashlib
import importlib
import os

import numpy as np
import pandas as pd

from common import OUT

C = importlib.import_module("clocksync.compass")
rng = np.random.default_rng(0)
ids = [f"D{i:03d}" for i in range(80)]
lab = pd.Series(["case"] * 20 + ["control"] * 60, index=ids)
donors = pd.DataFrame({"sex": rng.choice(["F", "M"], 80), "death": rng.choice(["fast", "vent"], 80)}, index=ids)
m = C.match(donors, lab, ("control", "case"), ["sex", "death"])
ctrl = sorted(m.index[m == "control"])
fp = hashlib.md5(",".join(ctrl).encode()).hexdigest()[:10]
line = f"PYTHONHASHSEED={os.environ.get('PYTHONHASHSEED', 'unset')}: {len(ctrl)} matched controls, fingerprint {fp}, first {ctrl[:5]}"
OUT.mkdir(exist_ok=True)
with open(OUT / "match_sessions.txt", "a") as f:
    f.write(line + "\n")
print(line)
