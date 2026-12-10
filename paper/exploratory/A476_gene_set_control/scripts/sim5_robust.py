"""A476 stage 5 at hospital hours, robustness of the circle-centred person volume (exploratory, 2026-12-10).

`sim5_hours.py` found that centring the clock plane's half-host states on an algebraic circle fit of the host (families
mean-centred) removes the window's leverage at 8-18 h with five anchors. This pass checks where it breaks: a narrower
window (6 h), four anchors (halves of two), noisier compartments (own noise x2, coupling at the low end of GTEx's
range), 60 donors, and all four at once. Scenarios: null, per-person amplitude (SD 0.3), shared person-level
programme, each in the window. Rule as `sim5_hours`: moment leverage permutation p < 0.05 and above the off-plane and
responsive families' 95th percentiles; centrings "mean", "circleclock" (simulation code: families centred on the
host mean) and "compass" (the shipped `moments.half_leverage(centre="circle")`: families centred per compartment).

    RUN_CAP_GB=20 paper/common/run.sh .../sim5_robust.py --reps 100 --jobs 16
Outputs: ../output/stage5_robust/<config>_<scenario>.csv.gz, ../output/stage5_robust_rates.csv
"""

from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

import sim
import sim5
import sim5_hours as H
from clocksync.moments import half_leverage, off_plane
from clocksync.pairwise import companions

OUT = sim.OUT / "stage5_robust"
#           window (h)   anchors psi  donors
CONFIGS = {"base":  ((8, 18), 5, 1.0, 120), "w6": ((9, 15), 5, 1.0, 120), "a4": ((8, 18), 4, 1.0, 120),
           "psi2":  ((8, 18), 5, 2.0, 120), "n60": ((8, 18), 5, 1.0, 60), "hard": ((9, 15), 4, 2.0, 120)}
SCENARIOS = ("null", "person03", "shared")
CENTRES = ("mean", "circleclock", "compass")


def replicate(cfg: str, scn: str, seed: int) -> dict:
    (lo, hi), n_anc, psi, n = CONFIGS[cfg]
    t, _ = H._cohort_window(scn, seed, lo, hi, n=n, psi=psi)
    anchors = sim5.ANCHORS[:n_anc]
    t = t[t.compartment.isin(anchors + ["epithelial"])].reset_index(drop=True)
    sets = companions(t, sim5.N_SETS, "responsive", np.random.default_rng([seed, 31, 1]), sim.WF)
    ws = {"clock": sim.WF, **{f"off_{i}": w for i, w in enumerate(off_plane(t, sim.WF, sim5.N_OFF,
                                                                            np.random.default_rng([seed, 41])))},
          **{f"responsive_{i}": w for i, w in enumerate(sets)}}
    rec = dict(config=cfg, scenario=scn, seed=seed)
    for c in CENTRES:
        if c == "compass":  # the shipped implementation: moments.half_leverage, per-compartment mean on the families
            ml = half_leverage(t, ws, anchors, 20, seed, centre="circle", n_perm=200)
            lev, p = float(ml["clock"]), float(ml.attrs["p"])
            q = [float(np.quantile(ml[ml.index.str.startswith(f + "_")].fillna(0.0), 0.95)) for f in ("off", "responsive")]
        else:
            L = H.leverages(t, ws, anchors, c, seed=seed)
            lev, p = L["clock"]
            q = [float(np.quantile(np.nan_to_num([v[0] for k, v in L.items() if k.startswith(f + "_")], nan=0.0), 0.95))
                 for f in ("off", "responsive")]
        rec.update({f"lev_{c}": lev, f"call_{c}": bool(p < 0.05 and all(lev > v for v in q)), f"perm_{c}": bool(p < 0.05)})
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    sim.limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    from joblib import Parallel, delayed
    for cfg in CONFIGS:
        for scn in SCENARIOS:
            f = OUT / f"{cfg}_{scn}.csv.gz"
            if f.exists() and "call_compass" not in pd.read_csv(f, nrows=1).columns:
                f.rename(f.with_suffix(".v1.gz"))  # first pass without the shipped implementation, kept
            if not f.exists():
                pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(replicate)(cfg, scn, s) for s in range(a.reps))).to_csv(
                    f, index=False)
                print(f"== {cfg} {scn} done", flush=True)
    d = pd.concat([pd.read_csv(f, keep_default_na=False) for f in sorted(OUT.glob("*.csv.gz"))])
    r = d.groupby(["config", "scenario"])[[f"call_{c}" for c in CENTRES if f"call_{c}" in d]].mean()
    r = r.round(3).unstack("scenario")
    r.to_csv(sim.OUT / "stage5_robust_rates.csv")
    print(r.to_string())


if __name__ == "__main__":
    main()
