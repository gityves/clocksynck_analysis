"""A474 B4: A470 E2a (lymphocytes in 9 healthy atlases) rerun with the new compass anchor default, scored with the
A470 criterion (pair lymphocytes clock-shaped above gene sets in <= 2 of 9; every "not detected" prints a bound).
Same inputs and settings as A470 (`e_cells.e2a`: A281 / A150 loader, tissue per atlas, fast mode, seed 0).

    python b4_e2a.py [--jobs 3] [--only NAME ...]
Outputs: output/e2a_<atlas>/ (compass tables), output/b4_e2a.csv.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
A470 = HERE.parents[1] / "A470_compass_port_check/scripts"
sys.path.insert(0, str(A470))
import pandas as pd  # noqa: E402

OUT = HERE.parent / "output"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    import clocksync as cs
    import e_cells as E
    from clocksync.config import limit_threads
    limit_threads(a.jobs)
    A281 = E.module("a474_a281", E.EXP / "A281_lymphocyte_clock/scripts/score_a281.py")
    A281.A150.ATLASES.update(A281.ATLASES)
    design = pd.read_csv(E.EXP / "A281_lymphocyte_clock/output/design.csv").dropna(subset=["pair_lymphocyte"])
    design = design.set_index("atlas")
    rows = []
    for name, tissue in E.ATLAS_TISSUE.items():
        if a.only and name not in a.only:
            continue
        pb = A281.A150.load_atlas(name, None, 0)["pb"].reset_index(drop=True)
        t0 = time.time()
        res = cs.compass(pb, tissue=tissue, anchors="auto", sampling="hospital hours", mode="fast", seed=0,
                         n_jobs=a.jobs, out_dir=OUT / f"e2a_{name}")
        (OUT / f"e2a_{name}" / "summary.txt").write_text(res.summary())
        p = res.pattern
        d = design.loc[name]
        r = p.loc[d.pair_lymphocyte]
        shaped = r.pattern == "clock-shaped" and bool(r.get("beats_gene_sets", False))
        st = p.loc[d.pair_stromal] if d.pair_stromal in p.index else None
        rows.append(dict(atlas=name, anchors=";".join(res.anchors.index[res.anchors.anchor]), rule=res.anchor_rule,
                         lymphocyte=d.pair_lymphocyte, C=r.C, pattern=r.pattern, above_gene_sets=shaped,
                         bound_text=r.bound_text, stromal_above=None if st is None else
                         bool(st.pattern == "clock-shaped" and st.beats_gene_sets), minutes=(time.time() - t0) / 60))
        print(name, "done", rows[-1], flush=True)
        pd.DataFrame(rows).to_csv(OUT / "b4_e2a.csv", index=False)
    t = pd.DataFrame(rows)
    bounds = all(isinstance(b, str) and b for b, pt in zip(t.bound_text, t.pattern) if pt != "clock-shaped")
    print(f"E2a: {int(t.above_gene_sets.sum())} of {len(t)} pair lymphocytes clock-shaped above gene sets; bounds "
          f"printed: {bounds}; verdict {'agrees' if t.above_gene_sets.sum() <= 2 and bounds and len(t) == 9 else 'no'}")


if __name__ == "__main__":
    main()
