"""A630, POST HOC: the mouse's agreement (H630.1) with each organ and each kind of cell left out; and whether the same organs are loud in two species or groups of donors.

    python post630_leave_out.py      # ../output/post_leave_out.csv, post_same_organs.csv
"""
import itertools
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import agree as A  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

Q, P, S, OUT, N = A.Q, A.P, A.S, A.OUT, 9999

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    A.limit_threads(8)
    G, M = P.load("mouse")
    perms = [Q.exchanges(len(M.organs), N, S.rng(6302, c)) for c in range(len(M.cells))]
    H = [[A.curves_of(G, M, (r, h))[0] for h in (0, 1)] for r in range(3)]
    rows = []
    for what, name, k in [("all", "", None)] + [("organ", o, i) for i, o in enumerate(M.organs)] + [("kind of cell", c, i) for i, c in enumerate(M.cells)]:
        T = []
        for a, b in H:
            a, b = a.copy(), b.copy()
            for v in (a, b):
                if what == "organ":
                    v[:, k] = np.nan
                if what == "kind of cell":
                    v[k] = np.nan
            T.append(A.pairs(a, b, perms))
        rows.append(dict(left_out=what, name=name, p=A.read(np.mean(T, 0))))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "post_leave_out.csv", index=False)
    print(r.round(4).to_string())

    o = pd.read_csv(OUT / "organs.csv")                                                # sizes of the supporting cells, mean of an organ
    m = o.assign(v=o["size"] * o.weight).groupby(["data", "organ"])[["v", "weight"]].sum()
    m = (m.v / m.weight).unstack("data")
    rng, rows = np.random.default_rng(6303), []
    for a, b in itertools.combinations(m.columns, 2):
        d = m[[a, b]].dropna()
        c = np.corrcoef(d[a], d[b])[0, 1]
        null = np.array([np.corrcoef(rng.permutation(d[a]), d[b])[0, 1] for _ in range(N)])
        rows.append(dict(one=a, other=b, organs=len(d), r=c, p_one_sided=(1 + (null >= c - 1e-12).sum()) / (N + 1)))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "post_same_organs.csv", index=False)
    print(r.round(3).to_string())
