"""Export the A17 learning table that `clocksync` ships for `anchors="auto"` (compass): one row per study x tissue x
family of the gate-passing healthy fits (mean coherence excess of the family's classes, SE = mean SE), exactly the
`learning` table of `compute_anchors.learn`. A new dataset is not in it, so the shipped rule is leave-one-study-out by
construction. Aggregates of public atlases only.

    python export_anchor_families.py          (after compute_coherence.py)
Output: clocksync/src/clocksync/data/anchor_families.csv; prints the check that the shipped selection reproduces the
frozen table (`common/anchors_a17.csv`).
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[4]))  # paper/
from common.paths import group_dir  # noqa: E402
sys.path.insert(0, str(group_dir("atlas_fits")))
import pandas as pd  # noqa: E402

import anchor_rule as R  # noqa: E402
from _shared import FOLDER_S04, frozen, registry  # noqa: E402
from common.paths import out_dir  # noqa: E402

DEST = Path(__file__).resolve().parents[5] / "clocksync" / "src" / "clocksync" / "data" / "anchor_families.csv"


def main():
    out = out_dir(FOLDER_S04, False)
    gates, classes = pd.read_csv(out / "a17_gates.csv").set_index("name"), pd.read_csv(out / "a17_coherence_classes.csv")
    reg = registry()
    names = [n for n in gates.index if gates.passed[n] and reg.tissue[n] != "multi"]
    ft = R.family_table(classes[classes.name.isin(names)].rename(columns={"name": "dataset"}))
    ft["study"], ft["tissue"] = ft.dataset.map(reg.study), ft.dataset.map(reg.tissue)
    tab = ft.groupby(["study", "tissue", "family"], as_index=False).agg(excess=("excess", "mean"), se=("se", "mean"))
    tab.to_csv(DEST, index=False, float_format="%.6g")
    print(f"{len(tab)} rows, {tab.study.nunique()} studies, {tab.tissue.nunique()} tissue groups -> {DEST}")

    import clocksync as cs
    old, ok, n = frozen(), 0, 0
    for name, g in old.groupby("target"):
        if name not in reg.index or not g.status.iloc[0].startswith("ok"):
            continue
        t = reg.loc[name]
        sel = cs.anchors.select(list(g.compartment), tissue=t.tissue, exclude_study=t.study, table=tab)[0]
        n += 1
        ok += set(sel) >= set(g.compartment[g.anchor.astype(bool)]) and len(sel) >= 3
    print(f"shipped selection (before the target's own pair confirmation) covers the frozen anchors in {ok} of {n} targets")


if __name__ == "__main__":
    main()
