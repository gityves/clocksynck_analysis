"""Power only (2026-12-21, before any registration; user: "lets see the power that we have"): obesity follow-up A
(body-wide coupling and BMI dose, RIN-rematched) and C (skeletal muscle alone). Permutation nulls only: no case-against-
control statistic is computed.

Designs (A164 / A235 labels, T2D donors excluded; 1:1 matching exact on sex and Hardy class, age caliper 5 y, nearest
age then ischaemic time; RIN caliper 0.25 as A450 used for obesity):
- obese:      BMI >= 30 against 18.5 <= BMI < 25;
- overweight: 25 <= BMI < 30 against 18.5 <= BMI < 25.
Per design and cohort (vent, fast): A233 machinery (`ML.build`, `ML.nulls_of` with 1000 within-set permutations,
`ML.power_rows`): null SD and MDE_80 of the pooled d* body-wide (every eligible tissue), over the A164 module, and per
tissue (muscle = follow-up C).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/obesity_followups/scripts/power_bodywide.py --jobs 4
Outputs (`../output/power_bodywide/`): power.csv, power_tissues.csv, matching.csv, eligible_summary.csv; draws cached.
Controlled access: labels and BMI stay in memory; aggregates only.
"""
import argparse
import sys
import time
from functools import partial
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "ledger_gaps/scripts"))
import rin_balance as RB  # noqa: E402  (puts the design scripts on the path)

ML = RB.ML
sys.path.insert(0, str(EXP / "A164_gtex_metabolic_matched/scripts"))
from compute_a164 import COMP, MET  # noqa: E402

OUT = HERE.parents[1] / "output" / "power_bodywide"
CAL = 0.25


def lean(q):
    return (q.bmi >= 18.5) & (q.bmi < 25) & (q.t2d == 0)


DESIGNS = {
    "obese": lambda q: ((q.bmi >= 30) & (q.t2d == 0), lean(q)),
    "overweight": lambda q: ((q.bmi >= 25) & (q.bmi < 30) & (q.t2d == 0), lean(q)),
}


def design(name):
    return ML.Design(name, DESIGNS[name], partial(ML.match_ratio, ratio=1), min_arm=0, min_cases=10,
                     balance=("age", "ischaemic_h", "bmi", "male"), modules={"module": MET, "companion": COMP})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--n-perm", type=int, default=1000)
    a = ap.parse_args()
    t0 = time.time()
    (OUT / "draws").mkdir(parents=True, exist_ok=True)  # ML.nulls_of caches its draws there
    cohorts = ML.load_cohorts()
    rin = RB.rin_table().to_dict()
    prows, trows, mrows = [], [], []
    for name in DESIGNS:
        d = design(name)
        with ML.rin_matching({name: CAL}, rin):
            plans, dss, anchors, pbs, M, Bt = ML.build(d, cohorts, tag=f"gtex_obfu_{name}")
        mrows.append(M)
        ML.say(f"{name}: " + "; ".join(f"{c} {len(p)} tissues" for c, p in plans.items()), f"({time.time() - t0:.0f}s)")
        nulls = ML.nulls_of(name, plans, dss, OUT, False, a.n_perm, a.jobs, 545)
        for label, names in (("bodywide", lambda t: True), ("module", MET), ("muscle", ["Muscle - Skeletal"]),
                             ("adipose", ["Adipose - Subcutaneous", "Adipose - Visceral (Omentum)"])):
            sel = ML.selection(plans, names)
            if sel:
                prows += ML.power_rows(nulls, plans, M, sel, label, name, 545)
        trows += ML.tissue_rows(nulls, plans, M, name)
        pd.DataFrame(prows).to_csv(OUT / "power.csv", index=False)
        pd.DataFrame(trows).to_csv(OUT / "power_tissues.csv", index=False)
    M = pd.concat(mrows, ignore_index=True)
    M.to_csv(OUT / "matching.csv", index=False)
    ML.eligibility_summary(M).to_csv(OUT / "eligible_summary.csv", index=False)
    P = pd.DataFrame(prows)
    pd.set_option("display.width", 250)
    print(P[P.readout == "d_star"].round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
