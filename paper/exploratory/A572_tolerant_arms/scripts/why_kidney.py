"""A572, POST HOC: what LR' sees and what V3 sees in the fetal kidney and heart.  python why_kidney.py  # output/why_kidney{,_blocks}.csv
Variance of the whitened genes along the clock plane (1 = independent genes), in its best and worst direction, with the offset taken
from the 14 genes (as LR') or from other genes; p of the best direction: genes permuted within blocks. Then T without each block."""
import warnings

import why_fetal as W
import numpy as np
import pandas as pd

M, A, R = W.M, W.A, W.R
P = R.CLOCK[:, :2]


def plane(y, codes, centre):
    f = len(y) - len(np.unique(codes))
    x = y - y.mean(1, keepdims=True) if centre else y
    v = (x ** 2).sum(0) / f
    if centre:
        Q = np.linalg.svd(np.ones((1, 14)))[2][1:].T
    else:
        Q = np.eye(14)
    H = np.linalg.inv(np.linalg.cholesky(Q.T @ np.diag(v) @ Q))
    q, r = np.linalg.qr(H @ Q.T @ P)
    u = x @ Q @ H.T @ q
    w, e = np.linalg.eigh(u.T @ u / f)
    d = np.linalg.solve(r, e[:, 1])  # state direction
    return w[1], w[0], np.mod(np.arctan2(d[1], d[0]) * A.HOURS, 12)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    A.limit_threads(2)
    A.unit = W.add
    for _ in A.fetal(0, np.random.default_rng(0)):
        pass
    rows, blocks = [], []
    for name, (y, codes, *_) in W.UNITS.items():
        rng = np.random.default_rng(5725)
        for c in (True, False):
            hi, lo, h = plane(y, codes, c)
            null = np.array([plane(M.scatter(y, codes, np.ones(14, bool), rng), codes, c)[0] for _ in range(499)])
            rows.append(dict(unit=name, offset="14 genes" if c else "other genes", best=hi, worst=lo, mean=(hi + lo) / 2, best_direction_h=h, null_q95=np.quantile(null, .95), p_best=(1 + (null >= hi).sum()) / 500))
        for b in np.unique(codes):
            i = codes != b
            if len(np.unique(codes)) > 1:
                f = i.sum() - len(np.unique(codes[i]))
                z = A.centre(y[i], codes[i])[0]
                blocks.append(dict(unit=name, left_out=b, size=int((~i).sum()), T=M.T_of(z.T @ z / f, f)[0][0]))
        if "kidney" in name or "heart" in name:
            print(name, "\n", pd.DataFrame(np.corrcoef(y.T), R.GENES, R.GENES).iloc[np.argsort(A.PEAK), np.argsort(A.PEAK)].round(2).to_string())
    print(dict(zip(R.GENES, A.PEAK.round(1))))
    for d, n in ((rows, "why_kidney"), (blocks, "why_kidney_blocks")):
        d = pd.DataFrame(d)
        d.to_csv(M.OUT / f"{n}.csv", index=False)
        print(d.round(3).to_string())
