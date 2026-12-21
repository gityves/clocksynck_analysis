"""Post hoc checks, label E (2026-12-21; user: "yes go ahead"): is the lower clock-plane variance of chronic-disease cases in
fast deaths (A382 / A450 Q_fast < 0, seen) a lower clock amplitude, or a narrower spread of the times of death of cases?

A382 statistic on the A450 RIN-rematched sets, fast cohort (GTEx time of death recorded). Per condition, over the tissue
cells of the fast cohort:
1. Spread of the time of death. Per cell and arm the resultant length R of exp(i w tod) (w = 2 pi / 24). If clock states
   rotate with the time of death at a fixed amplitude, the between-person variance scales with 1 - R^2, so the time of
   death alone predicts L_tod = log((1 - R_case^2) / (1 - R_control^2)); median over cells against Q_fast. Also R of the
   unique case and control donors, pooled over cells.
2. Timed amplitude. Per cell and arm, complex least squares of the clock state on (1, exp(i w tod), exp(-i w tod)) (both
   rotation senses, so no direction is chosen on the labels); amplitude^2 = |b+|^2 + |b-|^2; L_timed = log of the case /
   control ratio; median over cells, label null (1000 relabellings, the case swapped with a random member of its set,
   seeds [382, i, 11]). Recorded time of death is a noisy proxy of clock time: the timed amplitude is attenuated by the
   phase scatter, equally in both arms only if that scatter is equal.
Aggregates only (medians over cells, per-arm R over >= 10 donors); no per-donor time or phase is written.

    RUN_CAP_GB=40 paper/common/run.sh paper/exploratory/obesity_followups/scripts/tod_checks.py
Output: ../output/tod_checks/summary.csv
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

OUT = HERE.parents[1] / "output" / "tod_checks"
N_PERM = 1000
W_ = 2 * np.pi / 24


def R(t):
    return float(abs(np.mean(np.exp(1j * W_ * t)))) if len(t) else np.nan


def amp2(z, t):
    X = np.column_stack([np.ones(len(t)), np.exp(1j * W_ * t), np.exp(-1j * W_ * t)])
    b = np.linalg.lstsq(X, z, rcond=None)[0]
    return float(abs(b[1]) ** 2 + abs(b[2]) ** 2)


def L_timed(st, tod, arms):
    out = []
    for k, (a, b) in arms.items():
        z = st[k][0]
        if len(a) < 8 or len(b) < 8:
            continue
        out.append(np.log(amp2(z[a], tod[k][a]) / amp2(z[b], tod[k][b])))
    return float(np.nanmedian(out)) if out else np.nan


def main():
    limit_threads(4)
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    with ML.rin_matching(calipers(), RB.rin_table().to_dict()):
        co, _, designs, _ = a382.setup()
    don = ML.load_cohorts()["fast"][2]
    tod_of = don.tod.astype(float)
    tod_of.index = tod_of.index.astype(str)
    fast = co["fast"]
    tod = {}
    for t, pos in fast.pos.items():
        donors = [None] * len(pos)
        for d, k in pos.items():
            donors[k] = d
        tod[("fast", t)] = tod_of.reindex(donors).to_numpy(float)
    rows = []
    for i, (c, arms) in enumerate(designs.items()):
        fa = {k: s for k, s in arms.items() if k[0] == "fast"}
        if len(fa) < 5:
            continue
        st = {k: fast.zv(WF, k[1]) for k in fa}
        base = {k: s.arms() for k, s in fa.items()}
        q_fast = a382.Q_of(st, base)
        ltod, rc, rk = [], [], []
        cases, ctls = set(), set()
        inv = {k: {v: d for d, v in fast.pos[k[1]].items()} for k in fa}
        for k, (a, b) in base.items():
            ra, rb = R(tod[k][a]), R(tod[k][b])
            rc.append(ra)
            rk.append(rb)
            ltod.append(np.log((1 - ra ** 2) / (1 - rb ** 2)))
            cases |= {inv[k][j] for j in a}
            ctls |= {inv[k][j] for j in b}
        lt = L_timed(st, tod, base)
        rng = np.random.default_rng([382, i, 11])
        null = np.array([L_timed(st, tod, {k: s.relabel(rng) for k, s in fa.items()}) for _ in range(N_PERM)])
        tc, tk = tod_of.reindex(sorted(cases)).dropna().to_numpy(), tod_of.reindex(sorted(ctls)).dropna().to_numpy()
        rows.append(dict(condition=c, cells=len(fa), case_donors=len(tc), control_donors=len(tk), Q_fast=q_fast,
                         R_case_donors=R(tc), R_control_donors=R(tk),
                         median_R_case_cell=float(np.median(rc)), median_R_control_cell=float(np.median(rk)),
                         L_tod_predicted_median=float(np.median(ltod)),
                         L_timed_median=lt, L_timed_null_sd=float(np.nanstd(null)),
                         L_timed_p_lower=float((1 + np.sum(null <= lt)) / (1 + np.isfinite(null).sum()))))
        print(c, f"{time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
