"""Audit, from the outputs of `check_window.py`: is the inflation of the joint offset distance Q (and of per-compartment
offset z) under unequal host spread what unequal precision predicts?

An offset read on an arm's host has sampling variance about proportional to 1 / V (V the arm's host spread). Label
permutations mix the arms, so the null variance is that of two arms of spread (V0 + V1) / 2. With r = V1 / V0, each
term of Q = sum_k (offset_k / null SD_k)^2 is then inflated by

    (1 + 1/r) (1 + r) / 4        (1 at r = 1; 1.69 at r = 0.22)

(a calculation for equal arm sizes, not a simulation). Compared with the observed median Q per scenario over the median
at equal windows.

    python window_q_inflation.py   ->  output/window/q_inflation.csv
"""

import numpy as np
import pandas as pd

from common import OUT


def main():
    d = pd.read_csv(OUT / "window" / "draws.csv", keep_default_na=False, na_values=[""])
    q = d[d.statistic == "offsets (joint)"]
    t = q.groupby("scenario").agg(median_Q=("estimate", "median"), median_log_V_ratio=("log_V_ratio", "median"),
                                  p_below_005=("p", lambda s: float((s < 0.05).mean())),
                                  called_reorganized=("verdict", lambda s: float((s == "reorganized").mean())),
                                  n=("estimate", "size"))
    r = np.exp(t.median_log_V_ratio)
    t["predicted_inflation"] = (1 + 1 / r) * (1 + r) / 4
    t["observed_inflation"] = t.median_Q / t.loc["same", "median_Q"]
    t.to_csv(OUT / "window" / "q_inflation.csv")
    print(t.round(3).to_string())


if __name__ == "__main__":
    main()
