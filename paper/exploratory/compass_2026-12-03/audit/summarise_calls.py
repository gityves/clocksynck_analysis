"""Audit: summary tables of `check_window.py` and `check_noise_arms.py` outputs.

Body statistics: share of cohorts per verdict word ("quieter", "louder", "noisier", "steadier", "detached", "more
coupled", "reorganized", ...; a verdict that is not a call counts as "no call"). Per compartment: share of
compartment-cohort pairs whose manifestation contains each call word, anchors and organs apart.

    python summarise_calls.py window       ->  output/window/{body_summary.csv, compartment_summary.csv}
    python summarise_calls.py noise_arms   ->  output/noise_arms/{body_summary.csv, compartment_summary.csv}
"""

import sys

import numpy as np
import pandas as pd

from common import ANCHORS, OUT

WORDS = ("detached", "more coupled", "quieter", "louder", "noisier", "steadier", "shifted (earlier)",
         "shifted (later)", "moves with gene sets", "steady", "undecided")
BODY_WORDS = ("quieter", "louder", "noisier", "steadier", "detached", "more coupled", "reorganized")


def body_word(v: str) -> str:
    v = str(v)
    for w in BODY_WORDS:
        if v.startswith(w):
            return w
    return "no call" if v not in ("n/a",) else "n/a"


def main():
    name = sys.argv[1]
    d = OUT / name
    draws = pd.read_csv(d / "draws.csv", keep_default_na=False, na_values=[""])
    calls = pd.read_csv(d / "calls.csv", keep_default_na=False, na_values=[""])
    draws["word"] = draws.verdict.map(body_word)
    body = (draws.groupby(["scenario", "statistic"]).word.value_counts(normalize=True).rename("share").reset_index())
    n = draws.groupby(["scenario", "statistic"]).size().rename("n_cohorts").reset_index()
    body = body.merge(n, on=["scenario", "statistic"])
    body.to_csv(d / "body_summary.csv", index=False)
    calls["role"] = np.where(calls.compartment.isin(ANCHORS), "anchor", "organ")
    rows = []
    for (scen, role), g in calls.groupby(["scenario", "role"]):
        m = g.manifestation.astype(str)
        rows.append(dict(scenario=scen, role=role, n=len(g),
                         **{w: float(m.str.contains(w, regex=False).mean()) for w in WORDS}))
    comp = pd.DataFrame(rows)
    comp.to_csv(d / "compartment_summary.csv", index=False)
    print(body.round(3).to_string(index=False))
    print(comp.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
