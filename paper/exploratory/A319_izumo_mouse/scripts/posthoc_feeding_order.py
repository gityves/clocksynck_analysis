"""A319 post hoc (2026-12-22, exploratory; user's question): what timed food does to each organ of the mice without a central clock.
Knockouts in constant darkness, without and with timed food (Izumo et al. 2014, published organ means): agreement between mice (R) and
hours from the liver, which do not depend on the zero of either time axis. No interval: only organ summaries are published.
Output: ../output/posthoc_feeding_order.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
o = pd.read_csv(OUT / "organs.csv")
wrap = lambda h: (h + 12) % 24 - 12
k = {c: o[(o.genotype == "BKO") & (o.condition == c)].set_index("organ") for c in ("DD", "FR")}
T = pd.DataFrame({f"{n}_{c}": v for c, x in k.items() for n, v in (("agreement", x.R), ("h_from_liver", wrap((x.mu_deg - x.mu_deg["Liver"]) / 15)))})
T["moved_h"] = wrap(T.h_from_liver_FR - T.h_from_liver_DD)
T.loc[["Liver", "Kidney", "Heart", "Lung", "Spleen", "Pituitary"]].round(2).to_csv(OUT / "posthoc_feeding_order.csv")
print(T.round(2).to_string())
