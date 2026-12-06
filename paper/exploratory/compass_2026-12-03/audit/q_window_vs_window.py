"""Audit: does `check_q_window.py` (clock statistic only, Holm over the four body-wide statistics) reproduce the Q of
`check_window.py` on the shared seeds 0-9, and does its "called" agree with compass's full verdict there (gene sets
included)? If so, its 30-cohort rate stands for compass's rate in this design.

    python q_window_vs_window.py   ->  output/q_window/reproduction.txt
"""

import pandas as pd

from common import OUT


def main():
    q = pd.read_csv(OUT / "q_window" / "draws.csv", keep_default_na=False, na_values=[""])
    w = pd.read_csv(OUT / "window" / "draws.csv", keep_default_na=False, na_values=[""])
    w = w[w.statistic == "offsets (joint)"][["scenario", "seed", "estimate", "p", "p_holm", "log_V_ratio", "verdict"]]
    m = q.merge(w, on=["scenario", "seed"], suffixes=("", "_window"))
    lines = [f"cohorts compared (seeds 0-9, 4 scenarios): {len(m)}",
             f"largest absolute difference: Q {(m.Q - m.estimate).abs().max():.3g}, p {(m.p - m.p_window).abs().max():.3g}, "
             f"Holm p {(m.p_holm - m.p_holm_window).abs().max():.3g}, log V ratio "
             f"{(m.log_V_ratio - m.log_V_ratio_window).abs().max():.3g}",
             "called here (rows) vs \"reorganized\" in check_window.py with the gene sets (columns):",
             pd.crosstab(m.called, m.verdict == "reorganized").to_string()]
    (OUT / "q_window" / "reproduction.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
