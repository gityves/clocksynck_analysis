"""Power only (2026-12-21, before any registration): is the chronic-disease loudness pattern "quieter in fast deaths, not in
ventilated donors" (A382 / A450, seen descriptively: Q_fast < Q_vent in all seven conditions) beyond the label noise of each
cohort, and do random gene sets show it?

A382 machinery on the A450 RIN-rematched sets (per-condition calipers of `ledger_gaps/output/a450/calipers.csv`):
- label null (1000 relabellings, case swapped with a random member of its set, seeds [382, i] as A382): SD of Q_vent,
  Q_fast and dQ = Q_fast - Q_vent per condition, and of the mean dQ over the seven conditions (relabelled jointly per
  draw; the conditions share controls, so the pooled SD is approximate);
- companions on the real labels (200 expression-matched, 200 responsive sets, A373 seeds): their dQ per condition and
  the mean over conditions. These are values of random gene sets, not of the clock.
No clock-gene Q of any arm is computed here.

    RUN_CAP_GB=40 paper/common/run.sh paper/exploratory/obesity_followups/scripts/power_cohorts.py
Outputs (`../output/power_cohorts/`): power.csv (per condition and pooled), companions.csv. Aggregates only.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "ledger_gaps/scripts"))
import rin_balance as RB  # noqa: E402
sys.path.insert(0, str(EXP / "A382_disease_loudness/scripts"))
import a382  # noqa: E402
from a373_age_loudness import WF, ML  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output" / "power_cohorts"
N_PERM = 1000


def calipers():
    c = pd.read_csv(EXP / "ledger_gaps/output/a450/calipers.csv")
    c = c[c.design.isin(["A382", "A233_A382"])]
    return dict(zip(c.contrast, c.caliper))


def q_cohort(st, arms, coh):
    return a382.Q_of(st, {k: v for k, v in arms.items() if k[0] == coh})


def main():
    limit_threads(4)
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    with ML.rin_matching(calipers(), RB.rin_table().to_dict()):
        co, sets, designs, _ = a382.setup()
    keys = sorted({k for a in designs.values() for k in a})
    clock = {k: co[k[0]].zv(WF, k[1]) for k in keys}
    comp = {(kind, j): {k: co[k[0]].zv(sets[k[0]][kind][j], k[1]) for k in keys}
            for kind in ("matched", "responsive") for j in range(a382.N_SETS)}
    print("states", f"{time.time() - t0:.0f} s", flush=True)
    rows, crows, dq_null = [], [], []
    for i, (c, arms) in enumerate(designs.items()):
        rng = np.random.default_rng([382, i])
        nv, nf = [], []
        for _ in range(N_PERM):
            ar = {k: s.relabel(rng) for k, s in arms.items()}
            nv.append(q_cohort(clock, ar, "vent"))
            nf.append(q_cohort(clock, ar, "fast"))
        nv, nf = np.array(nv), np.array(nf)
        dq_null.append(nf - nv)
        base = {k: s.arms() for k, s in arms.items()}
        for kind in ("matched", "responsive"):
            for j in range(a382.N_SETS):
                st = comp[(kind, j)]
                crows.append(dict(condition=c, kind=kind, set=j, Q_vent=q_cohort(st, base, "vent"),
                                  Q_fast=q_cohort(st, base, "fast")))
        rows.append(dict(condition=c, cells_vent=sum(k[0] == "vent" for k in arms),
                         cells_fast=sum(k[0] == "fast" for k in arms), sd_Q_vent=float(np.nanstd(nv)),
                         sd_Q_fast=float(np.nanstd(nf)), sd_dQ=float(np.nanstd(nf - nv)),
                         mde80_dQ=2.49 * float(np.nanstd(nf - nv))))
        print(c, f"{time.time() - t0:.0f} s", flush=True)
    D = np.nanmean(np.vstack(dq_null), 0)
    rows.append(dict(condition="mean of seven", sd_dQ=float(np.nanstd(D)), mde80_dQ=2.49 * float(np.nanstd(D))))
    C = pd.DataFrame(crows)
    C["dQ"] = C.Q_fast - C.Q_vent
    C.to_csv(OUT / "companions.csv", index=False)
    cm = C.groupby(["kind", "set"]).dQ.mean().groupby("kind").agg(["median", lambda x: x.quantile(0.05)])
    P = pd.DataFrame(rows)
    for kind in ("matched", "responsive"):
        g = C[C.kind == kind].groupby("condition").dQ
        P[f"{kind}_dQ_median"] = P.condition.map(g.median())
        P[f"{kind}_dQ_q05"] = P.condition.map(g.quantile(0.05))
        P.loc[P.condition == "mean of seven", f"{kind}_dQ_median"] = cm.loc[kind, "median"]
        P.loc[P.condition == "mean of seven", f"{kind}_dQ_q05"] = cm.loc[kind].iloc[1]
    P.to_csv(OUT / "power.csv", index=False)
    pd.set_option("display.width", 250)
    print(P.round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
