"""Phase limits of the chronic conditions (POST HOC summary, 2026-12-23): how large a phase change each condition excludes, for the organs together
(90 % intervals of A558, two one-sided tests at 5 %) and organ by organ (95 % intervals of the A558 compass runs; body organs, blood left out).
Writes output/phase_limits.csv and manuscript/draft/table_phase_limits.tex (aggregates only)."""
from pathlib import Path
import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[3]
NAMES = {"t2d": "T2D", "obese": "obesity", "htn": "hypertension", "ihd": "ischaemic heart disease", "copd": "COPD", "smoking": "smoking", "depression": "depression"}
LABEL = {"T2D": "Type 2 diabetes", "COPD": "COPD"}
pooled = pd.read_csv(P / "manuscript/figures/data/fig5_conditions.csv").query("axis == 'offset [h]'").set_index("condition")
rows = []
for key, name in NAMES.items():
    d = pd.read_csv(P / f"exploratory/A558_group_baselines/output/after/gtex_{key}/details/comparison.csv").query("status == 'ok'")
    d = d[~d.compartment.str.startswith("Brain") & (d.compartment != "Whole Blood")]
    limit = np.maximum(d.offset_diff_h_lo.abs(), d.offset_diff_h_hi.abs())
    r = pooled.loc[name]
    rows.append(dict(condition=name, pooled_later_h=-r.estimate, pooled_lo90=-r.hi90, pooled_hi90=-r.lo90, pooled_limit_h=max(abs(r.lo90), abs(r.hi90)), organs=len(d),
                     cases_median=d.donors_case.median(), controls_median=d.donors_control.median(), organ_limit_median_h=limit.median(), organ_limit_min_h=limit.min(), organ_limit_max_h=limit.max(),
                     organs_p05=int((d.p_offset < .05).sum()), organs_adjusted_p05=int((d.p_offset_adj < .05).sum()), smallest_adjusted_p=d.p_offset_adj.min()))
t = pd.DataFrame(rows); t.to_csv(Path(__file__).resolve().parents[1] / "output/phase_limits.csv", index=False)
print(t.round(2).to_string())
num = lambda v: f"{round(v, 1) + 0:.1f}".replace("-", "$-$")
body = "\n".join(f"{LABEL.get(r.condition, r.condition.capitalize())} & {num(r.pooled_later_h)} ({num(r.pooled_lo90)} to {num(r.pooled_hi90)}) & {r.organs} & {r.cases_median:.0f} / {r.controls_median:.0f} & "
                 f"{r.organ_limit_median_h:.1f} ({r.organ_limit_min_h:.1f}--{r.organ_limit_max_h:.1f}) \\\\" for r in t.itertuples())
(P / "manuscript/draft/table_phase_limits.tex").write_text(r"""% written by exploratory/A576_timed_calibration/scripts/phase_limits.py
\begin{table}[ht]
\centering
\small
\caption{Phase change that each chronic condition excludes. Organs together: change of phase (positive, later) with its 90\,\% interval, over the
metabolic organs for diabetes and obesity and over the organs of the body for the others. Single organs: persons per organ (median) and the largest change that the 95\,\% interval of
an organ still allows, median (range) over the organs of the body. No single organ was called after correction for the number of tests. Post hoc summary of the
registered comparisons.}
\label{tab:phaseLimits}
\begin{tabular}{lcccc}
\hline
Condition & Organs together [h] & Organs & Cases / controls & Limit of one organ [h] \\
\hline
""" + body + "\n\\hline\n\\end{tabular}\n\\end{table}\n")
