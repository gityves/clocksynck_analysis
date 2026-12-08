"""A472 Part B: family assignment from marker genes (`clocksync.anchors.marker_families`) against the curated family
of each harmonised compartment class (`clocksync.anchors.family`), on the 12 healthy single-cell atlases with
genome-wide pseudobulk tables (A281 list, loaded through the A150 loader). No clock-gene statistic is computed.

Per atlas: mean log fraction log((count + 0.5) / depth) of each marker gene per compartment (all compartments of the
table), `marker_families(means, min_z=1.0)`; unassigned compartments are recorded as such.
H472.1: anchor families pooled (fibroblast_stromal, endothelial, mural): precision >= 0.95, recall >= 0.80.

    python b_markers.py
Outputs: output/b_markers_calls.csv (atlas, compartment, curated, marker, n_donors), output/b_markers_summary.csv.
"""

from __future__ import annotations

import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "exploratory/A470_compass_port_check/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync import anchors as A  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "output"
ANCHOR_FAMILIES = ("fibroblast_stromal", "endothelial", "mural")


def main():
    from e_cells import EXP, module
    A281 = module("a472_a281", EXP / "A281_lymphocyte_clock/scripts/score_a281.py")
    A150 = A281.A150
    A150.ATLASES.update(A281.ATLASES)
    markers = sorted({g for gs in A.MARKERS.values() for g in gs})
    rows = []
    for name in A281.ATLASES:
        pb = A150.load_atlas(name, None, 0)["pb"].reset_index(drop=True)
        cols = {canonical(c): c for c in pb.columns}
        have = [g for g in markers if g in cols]
        y = np.log((pb[[cols[g] for g in have]].to_numpy(float) + 0.5) / pb.depth.to_numpy(float)[:, None])
        means = pd.DataFrame(y, columns=have).groupby(pb.compartment.to_numpy()).mean()
        calls = A.marker_families(means, min_z=1.0)
        nd = pb.groupby("compartment").donor.nunique()
        for c in means.index:
            rows.append(dict(atlas=name, compartment=c, curated=A.family(c), marker=calls.get(c, "unassigned"),
                             n_donors=int(nd[c]), markers_found=len(have)))
        print(name, len(means), "compartments,", len(have), "of", len(markers), "markers", flush=True)
    t = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    t.to_csv(OUT / "b_markers_calls.csv", index=False)
    summ = []
    for fam in list(A.MARKERS) + ["anchor families"]:
        fs = ANCHOR_FAMILIES if fam == "anchor families" else (fam,)
        truth, call = t.curated.isin(fs), t.marker.isin(fs)
        exact = (t.marker == t.curated) if fam != "anchor families" else (t.marker.isin(fs) & t.curated.isin(fs))
        summ.append(dict(family=fam, n_curated=int(truth.sum()), n_called=int(call.sum()),
                         precision=(exact & call).sum() / call.sum() if call.sum() else np.nan,
                         recall=(exact & truth).sum() / truth.sum() if truth.sum() else np.nan,
                         unassigned_curated=int((truth & (t.marker == "unassigned")).sum())))
    s = pd.DataFrame(summ)
    p = s.set_index("family").loc["anchor families"]
    s["H472_1"] = ""
    s.loc[s.family == "anchor families", "H472_1"] = "PASS" if p.precision >= 0.95 and p.recall >= 0.80 else "FAIL"
    s.to_csv(OUT / "b_markers_summary.csv", index=False)
    print(s.round(3).to_string(index=False))
    print("compartments", len(t), "unassigned", int((t.marker == "unassigned").sum()))


if __name__ == "__main__":
    main()
