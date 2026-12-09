"""A475 row 2.3: circular SD of compass `offset_h` over the types of A437 (`a437_types.csv`) per organ, against
`a437_tests.csv` (H437.1, circ_sd_clock). Prints and writes output/p23_sd.csv."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p_23_type_offsets import ATLAS, OUT, circ_sd  # noqa: E402

old_t = pd.read_csv(ATLAS / "output/a437_types.csv")
old = pd.read_csv(ATLAS / "output/a437_tests.csv").query("test == 'H437.1'").set_index("organ")
rows = []
for d in sorted(OUT.iterdir()):
    if not (d / "reading.csv").exists():
        continue
    r = pd.read_csv(d / "reading.csv", index_col=0)
    ot = old_t[old_t.organ == d.name]
    types = [t for t in ot.type if t in r.index]
    a = pd.read_csv(d / "anchors.csv")
    rows.append(dict(organ=d.name, types_old=len(ot), types_in_compass=len(types), types_read_all=len(r),
                     sd_new_old_types=circ_sd(r.loc[types, "offset_h"]), sd_new_all=circ_sd(r.offset_h),
                     sd_old=float(old.loc[d.name, "circ_sd_clock"]), anchors=int(a.anchor.sum()),
                     missing=";".join(sorted(set(ot.type) - set(r.index)))))
R = pd.DataFrame(rows)
R["diff"] = R.sd_new_old_types - R.sd_old
R.to_csv(OUT.parent / "p23_sd.csv", index=False)
print(R.round(3).to_string())
