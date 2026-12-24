"""A592, POST HOC (after the shifts were seen): does the disease move the clocks of several organs of the same study by different hours?

    python organs.py      # ../output/organs.csv: per study, clock shift of each organ, largest difference, homogeneity test
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OUT = Path(__file__).resolve().parents[1] / "output"
GROUPS = {"arthritis": ("arthritis, liver", "arthritis, joint", "arthritis, muscle"),
          "methionine-choline deficient diet": ("fatty liver (methionine-choline deficient), liver", "fatty liver (methionine-choline deficient), SCN"),
          "ketogenic diet": ("ketogenic diet, liver", "ketogenic diet, gut"),
          "sleep loss": ("sleep loss, liver", "sleep loss, forebrain", "sleep loss, cerebellum"),
          "pancreatic tumour": ("pancreatic tumour, heart", "pancreatic tumour, diaphragm"),
          "high-fat diet, stem cells": ("high-fat diet, muscle stem cells", "high-fat diet, epidermal stem cells"),
          "ageing, stem cells": ("ageing, muscle stem cells", "ageing, epidermal stem cells")}


def main():
    t = pd.read_csv(OUT / "mouse.csv").drop_duplicates("name").set_index("name")
    t["se"] = (t.clock_shift_hi - t.clock_shift_lo) / 3.92
    rows = []
    for g, names in GROUPS.items():
        d = t.loc[list(names)]
        w = 1 / d.se**2
        Q = float((w * (d.clock_shift_h - (w * d.clock_shift_h).sum() / w.sum()) ** 2).sum())
        a, b = max(combinations(names, 2), key=lambda p: abs(d.clock_shift_h[p[0]] - d.clock_shift_h[p[1]]))
        diff, se = d.clock_shift_h[a] - d.clock_shift_h[b], float(np.hypot(d.se[a], d.se[b]))
        rows.append(dict(study=g, organs="; ".join(f"{n.split(', ')[-1]} {v:+.2f}" for n, v in d.clock_shift_h.items()), largest=f"{a.split(', ')[-1]} - {b.split(', ')[-1]}", difference_h=diff,
                         lo=diff - 1.96 * se, hi=diff + 1.96 * se, p_same=float(stats.chi2.sf(Q, len(d) - 1))))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "organs.csv", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 90)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
