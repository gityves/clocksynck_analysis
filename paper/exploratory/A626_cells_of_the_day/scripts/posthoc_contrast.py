"""A626, post hoc: two kinds of cells of the same donors against the same clock state (heart of organ donors: fibroblasts and heart muscle cells).

    python posthoc_contrast.py        # ../output/posthoc_contrast.csv

Error: spread of the same difference when the donors' states are exchanged (one exchange for all cells). Leaving out donors one by one gives errors four times too small here,
because the design and the main axes of a unit are fitted once.
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import link as K  # noqa: E402
import reference as R  # noqa: E402
import settings as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, CELLS, N = HERE.parents[1] / "output", ["cardiomyocyte", "fibroblast", "mural cell", "endothelium"], 4000

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(6)
    B = R.Bulk()
    U = [u for u in W.units(["heart"]) if u.cell in CELLS]
    rows = []
    for kind in ("body", "hour"):
        for what in ("all", "own"):
            V = {u.cell: K.Reading(u, B, kind) for u in U}
            read = lambda S: np.array([v.T(h, v.Q if what == "all" else v.Qc) / (v.full if what == "all" else v.fullc) for v, h in zip(V.values(), S)])                  # noqa: E731
            k, k0, c = read(K.states(U)), np.array([read(K.states(U, np.random.default_rng([6264, r]))) for r in range(N)]), list(V)
            m = c.index("cardiomyocyte")
            for n, x in enumerate(c):
                rows.append(dict(reference=kind, genes=what, what=x, value=k[n], se=k0[:, n].std(), p=(1 + (k0[:, n] >= k[n]).sum()) / (N + 1)))
                if n != m:
                    d, d0 = k[n] - k[m], k0[:, n] - k0[:, m]
                    rows.append(dict(reference=kind, genes=what, what=f"{x} - cardiomyocyte", value=d, se=d0.std(), p=(1 + (np.abs(d0) >= abs(d)).sum()) / (N + 1)))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "posthoc_contrast.csv", index=False)
    print(t.round(4).to_string())
