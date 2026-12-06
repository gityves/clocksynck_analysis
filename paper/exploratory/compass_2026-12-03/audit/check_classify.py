"""Audit, wording of the per-compartment verdicts (compass `_classify`), on a constructed contrast (no data): can a
compartment be "steady" while one of its axes is significant but not called ("moves with gene sets" or "moves with
companions")? COMPASS_PIPELINE_2026-12-03.md (line 66) says such an axis is "undecided (never steady)".

Case A: offset shifted 0.4 h with null SD 0.08 h (|z| 5, significant, inside the 1 h margin), gene-set 95th percentile
        of |z| 6 (the sets move as much): offset "moves with gene sets"; coupling and volume unchanged and precise.
Case B: own noise doubled (|z| 5) and the sets move as much; coupling, volume and offset unchanged and precise (the
        noise axis has no margin).
Case C: as A, gene sets below the clock (|z95| 2): the shift is called.

    python check_classify.py   ->  output/classify_cases.csv
"""

import importlib
from types import SimpleNamespace

import numpy as np
import pandas as pd

from common import OUT

C = importlib.import_module("clocksync.compass")
COLS = dict(coupling=("d_star", "p_star", "se_d_star"), volume=("log_z2_ratio", "p_log_z2", "se_log_z2_ratio"),
            noise=("log_psi_ratio", "p_log_psi", "se_log_psi_ratio"),
            offset=("offset_diff_h", "p_offset", "se_offset_diff_h"))
SD = dict(coupling=0.02, volume=0.05, noise=0.1, offset=0.08)  # null SDs: precise readings
N_PERM = 500


def contrast(est: dict):
    """One target compartment `k` plus 11 unchanged ones (so BH has a family); permutation p from normal draws."""
    rng = np.random.default_rng(0)
    ks = ["k"] + [f"other{i}" for i in range(11)]
    rows, null, obs = {}, {}, {}
    for a, (col, pcol, secol) in COLS.items():
        nd = pd.DataFrame({k: rng.normal(0, SD[a], N_PERM) for k in ks})
        e = pd.Series({k: (est.get(a, 0.0) if k == "k" else rng.normal(0, SD[a] / 3)) for k in ks})
        null[col], obs[col] = nd, e
        for k in ks:
            r = rows.setdefault(k, dict(status="ok", n_perm=N_PERM))
            r[col], r[secol] = float(e[k]), SD[a]
            r[pcol] = (1 + np.sum(np.abs(nd[k].to_numpy()) >= abs(e[k]))) / (1 + N_PERM)
    tab = pd.DataFrame.from_dict(rows, orient="index")
    tab["log_V_ratio"] = 0.0
    return SimpleNamespace(table=tab, null=null, observed=obs)


def q95(level):
    ks = ["k"] + [f"other{i}" for i in range(11)]
    return {kind: {a: pd.Series({k: level for k in ks}) for a in C.AXES} for kind in C.KINDS}


def main():
    cases = {"A: offset 0.4 h, |z| 5, sets |z95| 6": (dict(offset=0.4), 6.0),
             "B: own noise x2, |z| 5, sets |z95| 6": (dict(noise=0.5), 6.0),
             "C: offset 0.4 h, |z| 5, sets |z95| 2": (dict(offset=0.4), 2.0)}
    out = []
    for name, (est, level) in cases.items():
        tab = C._classify(contrast(est), [], C.MARGINS, ("control", "case"), q95(level), True, set())
        r = tab.loc["k"]
        out.append(dict(case=name, manifestation=r.manifestation, call_offset=r.call_offset, call_noise=r.call_noise,
                        equivalent_offset=r.equivalent_offset, p_offset_adj=r.p_offset_adj,
                        p_noise_adj=r.p_noise_adj, excluded=r.excluded))
    d = pd.DataFrame(out)
    OUT.mkdir(exist_ok=True)
    d.to_csv(OUT / "classify_cases.csv", index=False)
    print(d.to_string(index=False))


if __name__ == "__main__":
    main()
