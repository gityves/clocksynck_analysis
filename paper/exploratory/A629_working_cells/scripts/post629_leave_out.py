"""A629, POST HOC: the slopes of the animals with each organ left out (does one organ carry the mouse's result).

    python post629_leave_out.py      # ../output/post_leave_out.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import work as W  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

Q, P, S, OUT, N = W.Q, W.P, W.S, W.OUT, 9999

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    W.limit_threads(8)
    rows = []
    for j, data in enumerate(P.SETS[1:]):
        G, M, E = W.load(data)
        x, perm, sq = Q.strengths(M, G)["between"], Q.exchanges(len(M.organs), N, S.rng(6291, j)), lambda g, i, k: g.squares(i, None, k)
        w, C = Q.sizes(E, G, W.WORK, sq).between, [Q.sizes(M, G, c, sq).between for c in M.cells]
        for o in [None, *range(len(M.organs))]:
            y = np.where(np.arange(len(x)) == (-1 if o is None else o), np.nan, x)
            for what, curves in ((W.WORK, [w]), ("supporting cells", C)):
                rows.append(S.row(Q.Slope([(y, curves, Q.TAU["between"])], perm), data=data, without="" if o is None else M.organs[o], what=what))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "post_leave_out.csv", index=False)
    print(r.round(3).to_string())
