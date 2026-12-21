"""Post hoc, label E (2026-12-21; user: "so this is at the patient level, it does not impact particular organs?"): is the
lower clock amplitude of chronic-disease cases in fast deaths (A382 / A450 Q_fast < 0 in seven conditions, seen) shared by
the organs, or carried by a few?

A382 statistic on the A450 RIN-rematched sets, per condition and tissue cell (cohort, tissue): L_t = log(W_case /
W_control). Per condition and cohort:
- the per-tissue L_t and their label-null SD (1000 relabellings, seeds [382, i, 7]);
- heterogeneity: H = sum_t (L_t - mean)^2 / sd_t^2 against its label null (organ-specific changes give H above the null;
  a shared shift does not);
- share of tissues with L_t < 0, against the same share on the null and on the 200 expression-matched sets (real labels).
Aggregates only (each cell pools >= 10 matched sets).

    RUN_CAP_GB=40 paper/common/run.sh paper/exploratory/obesity_followups/scripts/tissues_fast.py
Outputs: ../output/tissues_fast/{tissues,summary}.csv
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "ledger_gaps/scripts"))
sys.path.insert(0, str(HERE.parent))
import rin_balance as RB  # noqa: E402
sys.path.insert(0, str(EXP / "A382_disease_loudness/scripts"))
import a382  # noqa: E402
from a373_age_loudness import WF, ML  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from power_cohorts import calipers  # noqa: E402

OUT = HERE.parents[1] / "output" / "tissues_fast"
N_PERM = 1000


def L_cells(st, arms):
    out = {}
    for k, (a, b) in arms.items():
        wa, wb = a382.W_arm(*st[k], a), a382.W_arm(*st[k], b)
        out[k] = np.log(wa / wb) if (wa > 0 and wb > 0) else np.nan
    return out


def main():
    limit_threads(4)
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    with ML.rin_matching(calipers(), RB.rin_table().to_dict()):
        co, sets, designs, _ = a382.setup()
    keys = sorted({k for a in designs.values() for k in a})
    clock = {k: co[k[0]].zv(WF, k[1]) for k in keys}
    comp = [{k: co[k[0]].zv(sets[k[0]]["matched"][j], k[1]) for k in keys} for j in range(a382.N_SETS)]
    print("states", f"{time.time() - t0:.0f} s", flush=True)
    trows, srows = [], []
    for i, (c, arms) in enumerate(designs.items()):
        base = {k: s.arms() for k, s in arms.items()}
        obs = L_cells(clock, base)
        rng = np.random.default_rng([382, i, 7])
        null = [L_cells(clock, {k: s.relabel(rng) for k, s in arms.items()}) for _ in range(N_PERM)]
        cset = [L_cells(st, base) for st in comp]
        for coh in ("fast", "vent"):
            ks = [k for k in arms if k[0] == coh]
            if len(ks) < 5:
                continue
            Lo = np.array([obs[k] for k in ks])
            N = np.array([[n[k] for k in ks] for n in null])
            Cm = np.array([[s[k] for k in ks] for s in cset])
            sd = np.nanstd(N, 0)
            for k, lo, s in zip(ks, Lo, sd):
                trows.append(dict(condition=c, cohort=coh, tissue=k[1], n_sets=len(arms[k].n), L=float(lo), null_sd=float(s),
                                  z=float(lo / s), matched_median=float(np.nanmedian(Cm[:, ks.index(k)]))))

            def H(x):
                m = np.nansum(x / sd ** 2, -1) / np.nansum(1 / sd ** 2)
                return np.nansum(((x - m[..., None]) / sd) ** 2, -1)
            h_obs, h_null = float(H(Lo[None])[0]), H(N)
            neg = float(np.nanmean(Lo < 0))
            srows.append(dict(condition=c, cohort=coh, tissues=len(ks), median_L=float(np.nanmedian(Lo)),
                              weighted_mean_L=float(np.nansum(Lo / sd ** 2) / np.nansum(1 / sd ** 2)),
                              share_negative=neg, share_negative_null_q95=float(np.nanquantile(np.nanmean(N < 0, 1), 0.95)),
                              share_negative_matched_median=float(np.nanmedian(np.nanmean(Cm < 0, 1))),
                              H=h_obs, H_null_median=float(np.nanmedian(h_null)), H_p=float((1 + np.sum(h_null >= h_obs)) /
                                                                                            (1 + len(h_null)))))
        print(c, f"{time.time() - t0:.0f} s", flush=True)
    T = pd.DataFrame(trows)
    S = pd.DataFrame(srows)
    T.to_csv(OUT / "tissues.csv", index=False)
    S.to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(S.round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
