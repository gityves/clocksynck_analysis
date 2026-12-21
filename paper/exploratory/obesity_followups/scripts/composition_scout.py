"""Scout (2026-12-21, no clock statistic): do obese and lean fast-death donors differ in tissue composition (cell-type
marker scores), in the organs that carry the obesity coupling lean (A450)? Obese BMI >= 30, lean 18.5-25, both without
T2D, fast cohort, ventilated donors removed; unmatched. Per tissue and marker family: standardised mean difference of
the score (mean z-scored log CPM of the markers present). Aggregates only.

    python composition_scout.py
Output: ../output/composition/smd.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "A382_disease_loudness/scripts"))
import a382  # noqa: E402,F401  (path setup for the ML import)
from a373_age_loudness import ML  # noqa: E402
from common import gtex  # noqa: E402

TISSUES = ("Muscle - Skeletal", "Adipose - Visceral (Omentum)", "Adipose - Subcutaneous", "Nerve - Tibial",
           "Liver", "Artery - Tibial", "Skin - Sun Exposed (Lower leg)")
MARKERS = {"adipocyte": ["ADIPOQ", "PLIN1", "LEP", "CIDEC"], "fibro_FAP": ["PDGFRA", "DCN", "LUM"],
           "macrophage": ["CD68", "CD163", "MRC1"], "endothelial": ["PECAM1", "VWF", "CDH5"],
           "immune": ["PTPRC"], "slow_fibre": ["MYH7", "TNNT1", "MYL3"], "fast_fibre": ["MYH2", "MYH1", "ACTN3"],
           "hypoxia_stress": ["VEGFA", "SLC2A1", "ADM"]}


def main():
    ph = gtex.phenotypes(["DTHVNT"])
    vent = set(ph.index[ph.DTHVNT == 1].astype(str))
    ML.COH = {"fast": ML.COH["fast"]}
    q = ML.load_cohorts()["fast"][1]
    q.index = q.index.astype(str)
    obese = set(q.index[(q.bmi >= 30) & (q.t2d == 0)]) - vent
    lean = set(q.index[(q.bmi >= 18.5) & (q.bmi < 25) & (q.t2d == 0)]) - vent
    genes = sorted({g for v in MARKERS.values() for g in v})
    rows = []
    for t in TISSUES:
        pb, _ = gtex.load(tissues=[t], hardy=ML.COH["fast"], genes="all", depth="library_size", require_tod=True)
        pb["donor"] = pb.donor.astype(str)
        y = np.log(pb[[g for g in genes if g in pb]].to_numpy(float) / pb.depth.to_numpy(float)[:, None] * 1e6 + 1)
        y = pd.DataFrame((y - y.mean(0)) / np.where(y.std(0) > 0, y.std(0), 1), columns=[g for g in genes if g in pb])
        a, b = pb.donor.isin(obese).to_numpy(), pb.donor.isin(lean).to_numpy()
        for fam, gs in MARKERS.items():
            gs = [g for g in gs if g in y]
            if not gs:
                continue
            s = y[gs].mean(1).to_numpy()
            sd = np.sqrt((s[a].var() + s[b].var()) / 2)
            rows.append(dict(tissue=t, family=fam, n_obese=int(a.sum()), n_lean=int(b.sum()),
                             smd=float((s[a].mean() - s[b].mean()) / sd)))
    d = pd.DataFrame(rows)
    d.to_csv(HERE.parents[1] / "output/composition/smd.csv", index=False)
    print(d.pivot(index="family", columns="tissue", values="smd").round(2).to_string())
    print(d.groupby("tissue")[["n_obese", "n_lean"]].first().to_string())


if __name__ == "__main__":
    main()
