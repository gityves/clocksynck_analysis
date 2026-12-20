"""A534 stage 1, step 1: aggregate donor inventory per tissue (tod available, fast deaths, deaths 08-18 h) and the Hardy
fallback rule per design (n = 65, 179). Aggregates only."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
from common import gtex  # noqa: E402

TISSUES = {"breast": "Breast - Mammary Tissue", "lung": "Lung", "kidney": "Kidney - Cortex", "liver": "Liver",
           "thyroid": "Thyroid", "prostate": "Prostate", "colon": "Colon - Transverse", "stomach": "Stomach",
           "oesophagus": "Esophagus - Mucosa", "uterus": "Uterus"}
SIZES = (65, 179)
HOSP = (8.0, 18.0)


def inventory(tissue_names=TISSUES):
    pb, don = gtex.load(list(tissue_names.values()), hardy=(0, 1, 2, 3, 4), genes="clock")
    rows = []
    for key, name in tissue_names.items():
        d = don.loc[pb.loc[pb.compartment == name, "donor"]]
        hosp = (d.tod >= HOSP[0]) & (d.tod < HOSP[1])
        fast = d.hardy.isin(gtex.FAST)
        row = dict(tissue=key, donors_tod_all_hardy=len(d), fast=int(fast.sum()), fast_hosp=int((fast & hosp).sum()),
                   all_hosp=int(hosp.sum()))
        for n in SIZES:
            for cond, nf, na in (("a", row["fast"], row["donors_tod_all_hardy"]), ("b", row["fast_hosp"], row["all_hosp"])):
                mode = "fast" if nf >= 1.2 * n else "all_hardy_stratum" if na >= 1.2 * n else "not_computed"
                row[f"mode_n{n}_{cond}"] = mode
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    out = HERE.parents[1] / "output" / "calibration" / "inventory.csv"
    inv = inventory()
    inv.to_csv(out, index=False)
    print(inv.to_string())
