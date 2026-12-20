"""A538 descriptive run (registered fallback, "A538 power note"): one run on the primary, all-152 and stored-call sets.

Same estimator as `a538_power.py` (T, T0 from 500 within-stratum gene-wise permutations, D, R, companions 200 + 200, clonal / tumour-level rules),
paired bootstrap 2,000 within strata. `--check`: clock genes scrambled across patients within strata (the same permutation for a patient's four
pseudobulks), no state planted: expected null-like C_sub, C_half and no clonal reading. Real run: Sim objects built from the real clock genes here
only (this is the scoring script). C_half is also compared with the pooled cross-half C_x of the A486 random halves (all cancer cells) of the same patients.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A538_subclones/scripts/a538_score.py [--check]
-> output/score/{tests,companions}.csv  (or output/score_check/)
"""
from __future__ import annotations

import argparse
import time
import warnings

import numpy as np
import pandas as pd

import a538_power as P
from clocksync.config import limit_threads

OUT = P.OUT
G = P.G
NB = 2000


def real_sim(D):
    y = np.stack([D.PD @ np.log((D.cl[k] + 0.5) / D.depth[k][:, None]) for k in range(4)])
    return P.Sim(y, P._TOKEN)


def score_one(sim, D, q, rng):
    P._need(sim)
    y = sim.y
    c1, t1, c2, t2 = [float(v[0]) for v in P.stat_pair(y)]
    t0s = P.centred_T(y[0][None], y[1][None], D, rng)
    t0h = P.centred_T(y[2][None], y[3][None], D, rng)
    Dv, Rv = c2 - c1, (t1 - t0s) / (t2 - t0h)
    bi = D.boot_index(NB, rng)
    b1, bt1, b2, bt2 = P.stat_pair(y, bi)
    Db, Rb = b2 - b1, (bt1 - t0s) / (bt2 - t0h)
    p = float((Db <= 0).mean())
    beyond = Dv > max(q["matched"]["D95"], q["responsive"]["D95"])
    r_low = Rv < min(q["matched"]["R05"], q["responsive"]["R05"])
    lo, hi = float(np.quantile(Rb, .05)), float(np.quantile(Rb, .95))
    return dict(C_sub=c1, C_half=c2, C_sub_lo=float(np.quantile(b1, .05)), C_sub_hi=float(np.quantile(b1, .95)),
                C_half_lo=float(np.quantile(b2, .05)), C_half_hi=float(np.quantile(b2, .95)),
                T_sub_centred=t1 - t0s, T_half_centred=t2 - t0h, D=Dv, D_lo=float(np.quantile(Db, .05)), D_hi=float(np.quantile(Db, .95)), D_p=p,
                R=Rv, R_lo=lo, R_hi=hi, D_beyond_companions=bool(beyond), R_below_companions=bool(r_low),
                clonal_reading=bool(Dv > 0 and p < 0.05 and (beyond or r_low)),
                tumour_level_reading=bool(lo > 0.8 and hi < 1.25 and not beyond))


def a486_cx(D):
    """Pooled cross-half C_x of the A486 random halves (all cancer cells) of the patients of D (same centring and estimator)."""
    from a486 import CACHE
    rows = []
    for f in sorted(CACHE.glob("half_*.parquet")):
        g = pd.read_parquet(f, columns=["donor", "unit", "half", "n_cells", "depth", *P.BASE.genes])
        g = g[(g.unit == "cancer") & g.donor.isin(set(D.donors))]
        if len(g):
            rows.append(g)
    A = pd.concat(rows)
    y = {}
    for h in ("A", "B"):
        t = A[A.half == h].set_index("donor").reindex(D.donors)
        y[h] = D.PD @ np.log((t[list(P.BASE.genes)].to_numpy(float) + 0.5) / t.depth.to_numpy(float)[:, None])
    c, _ = P.EST.one(y["A"][None], y["B"][None])
    return float(c[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--sets", default="primary,all,stored")
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = OUT / ("score_check" if a.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    tests, comps = [], []
    for w in a.sets.split(","):
        D = Data = P.Data(w)
        C, q = P.companions(D, P.N_SET)
        comps.append(C.assign(set=w))
        rng = np.random.default_rng([538, 9, a.check, len(w)])
        sim = P.simulate(D, "a", 0.0, rng) if a.check else real_sim(D)
        row = score_one(sim, D, q, rng)
        row.update(set=w, n_patients=D.n, n_strata=len(D.groups), n_dropped_singleton=D.n_dropped, median_cells_per_pseudobulk=float(np.median(D.cells[0])),
                   companion_D_q95_matched=q["matched"]["D95"], companion_D_q95_responsive=q["responsive"]["D95"],
                   companion_R_q05_matched=q["matched"]["R05"], companion_R_q05_responsive=q["responsive"]["R05"],
                   companion_median_D=float(C.D.median()), companion_median_R=float(C.R.median()),
                   mode="scrambled_check" if a.check else "real")
        if not a.check:
            row["A486_C_x_same_patients"] = a486_cx(D)
        tests.append(row)
        P.log(f"{w}: n={D.n} C_sub {row['C_sub']:.3f} C_half {row['C_half']:.3f} D {row['D']:.3f} p {row['D_p']:.3f} R {row['R']:.3f} "
              f"[{row['R_lo']:.2f},{row['R_hi']:.2f}] clonal {row['clonal_reading']} tumour {row['tumour_level_reading']}")
    pd.DataFrame(tests).to_csv(out / "tests.csv", index=False)
    pd.concat(comps).to_csv(out / "companions.csv", index=False)
    P.log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
