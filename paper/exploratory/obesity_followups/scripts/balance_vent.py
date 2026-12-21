"""Balance check (2026-12-21, no clock statistic): in the A450-rematched A382 matched sets, do cases and controls differ in
ventilator time (ventilated cohort) or in donor cohort (organ donor vs post-mortem), which could make the ventilated loudness
contrast lean positive? Aggregates only: per condition and cohort, the case-minus-control standardised mean difference
over matched case-tissue sets (donors counted once per tissue, as in Q).

    python balance_vent.py
Output: ../output/power_cohorts/balance.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "ledger_gaps/scripts"))
import rin_balance as RB  # noqa: E402
sys.path.insert(0, str(EXP / "A382_disease_loudness/scripts"))
import a382  # noqa: E402
from a373_age_loudness import ML  # noqa: E402
from common import gtex  # noqa: E402
from power_cohorts import calipers  # noqa: E402


def smd(a, b):
    a, b = pd.Series(a, dtype=float).dropna(), pd.Series(b, dtype=float).dropna()
    s = np.sqrt((a.var() + b.var()) / 2)
    return float((a.mean() - b.mean()) / s) if s > 0 else np.nan


def main():
    cohorts = ML.load_cohorts()
    ph = gtex.phenotypes(["COHORT", "DTHVNTD", "DTHVNTDU"])
    vh = np.where(ph.DTHVNTDU.astype(str).str.lower().str.startswith("hour"), pd.to_numeric(ph.DTHVNTD, errors="coerce"),
                  np.where(ph.DTHVNTDU.astype(str).str.lower().str.startswith("day"),
                           24 * pd.to_numeric(ph.DTHVNTD, errors="coerce"), np.nan))
    cov = pd.DataFrame(dict(log_vent_h=np.log1p(vh), organ_donor=(ph.COHORT.astype(str) == "Organ Donor (OPO)").astype(float)),
                       index=ph.index.astype(str))
    rows = []
    with ML.rin_matching(calipers(), RB.rin_table().to_dict()):
        for c in a382.CONDITIONS:
            for coh, (pb, q, _) in cohorts.items():
                plan, _, _ = ML.make_plan(a382.design(c), q, pb, coh)
                case = [str(s[0]) for ss in plan.values() for s in ss]
                ctl = [str(d) for ss in plan.values() for s in ss for d in s[1:]]
                r = dict(condition=c, cohort=coh, case_tissue_sets=len(case))
                for v in cov:
                    r[f"smd_{v}"] = smd(cov[v].reindex(case), cov[v].reindex(ctl))
                    r[f"case_mean_{v}"] = float(cov[v].reindex(case).mean())
                    r[f"control_mean_{v}"] = float(cov[v].reindex(ctl).mean())
                rows.append(r)
    out = HERE.parents[1] / "output" / "power_cohorts" / "balance.csv"
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
