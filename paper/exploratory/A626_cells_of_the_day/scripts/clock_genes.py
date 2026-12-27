"""A626, post hoc control blind to outputs: do the clock genes of every cell type go with the clock state read in the donor's other cell types, at the right hour and on both axes?

    python clock_genes.py        # ../output/posthoc_clock_genes.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import link as K  # noqa: E402
import settings as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT, N = HERE.parents[1] / "output", 300

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(6)
    pd.set_option("display.width", 230), pd.set_option("display.max_rows", 200)
    w, rows = C.CLOCK, []
    X = pd.DataFrame(w.X - w.X.mean(0), index=list(w.genes))
    for u in W.units():
        j = u.genes.get_indexer([x for x in w.genes if x in u.genes])
        y, r = u.y[:, j], X.loc[u.genes[j]].to_numpy().T
        v = np.maximum(u.var[j], np.quantile(u.var[j], .25))
        Q, full = y @ (r / v).T, np.sum(r**2 / v)
        read = lambda h: np.linalg.solve(u.S(h), h.T @ Q) / full                       # noqa: E731
        M, M0 = read(u.c.h[0]), np.array([read(K.states([u], np.random.default_rng([7, i]))[0]) for i in range(N)])
        k = complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1])
        rows.append(dict(atlas=u.atlas, cell=u.cell, donors=len(u.donor), genes=len(j), kept=k.real, z=k.real / (M0[:, 0, 0] + M0[:, 1, 1]).std(), hours=np.angle(k) * 12 / np.pi, axis1=2 * M[0, 0], axis2=2 * M[1, 1], axis2_z=M[1, 1] / M0[:, 1, 1].std(),
                         spread=np.sqrt(np.trace(u.S(u.c.h[0])) / u.c.q.sum())))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "posthoc_clock_genes.csv", index=False)
    print(t.round(2).to_string())
    k = t[t.donors >= 25]
    print(len(k), "cell types with >= 25 donors: at the right side", (k.kept > 0).sum(), "| z > 2:", (k.z > 2).sum(), "| within 2 h:", (k.hours.abs() < 2).sum(), "| both axes positive:", ((k.axis1 > 0) & (k.axis2 > 0)).sum(), "| median |hours|", k.hours.abs().median().round(2))
