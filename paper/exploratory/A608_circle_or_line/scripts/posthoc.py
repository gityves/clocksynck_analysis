"""A608, POST HOC positive control: do the outputs follow the donor's shared time (clock of the other cells, h) round the circle? K = cov(y, h),
det K > 0 for a circle, 0 for one direction. No library is spared here: y and h come from different cells of one library.

    python posthoc.py      # ../output/posthoc_shared_time.csv
"""
import numpy as np
import pandas as pd
from a608 import ALL, BRAIN, M, OUT, det, tr, vec
from clocksync.config import limit_threads

limit_threads(4)
rows = []
for axes in (M.AXES, 0):
    for name, atlases in (("healthy donors", BRAIN), ("all donors", ALL)):
        R = M.load(atlases, axes, M.N_SETS, 4)
        W = M.weights(R, 2000, np.random.default_rng(6081))
        n = np.array([len(r["donor"]) for r in R], float) / sum(len(r["donor"]) for r in R)
        d, t, c, C = 0, 0, 0, 0
        for v, r, w in zip(n, R, W):
            s = np.mean(np.abs(r["x"]) ** 2)
            cov = lambda a, b, w: np.einsum("rn,an,bn->rab", w, a, b) - np.einsum("rn,an->ra", w, a)[:, :, None] * np.einsum("rn,bn->rb", w, b)[:, None, :]      # noqa: E731
            k = cov(vec(r["y"][:, 0]), vec(r["h"]), w) / s
            d, t = d + v * det(k), t + v * tr(k)
            c = c + v * np.array([det(cov(vec(r["y"][:, p]), vec(r["h"]), w[:1]) / s)[0] for p in range(1, r["y"].shape[1])])
            C = C + v * np.array([det(np.cov(vec(r["h"]), bias=True) / s), tr(np.cov(vec(r["h"]), bias=True) / s)])
        rows.append(dict(set=name, axes=axes, det=d[0], det_lo=np.quantile(d[1:], .025), det_hi=np.quantile(d[1:], .975), companion_q975=np.quantile(c, .975), trace=t[0], trace_lo=np.quantile(t[1:], .025),
                         circularity=np.sign(d[0]) * np.sqrt(abs(d[0]) / C[0]) / (t[0] / C[1])))
T = pd.DataFrame(rows)
T.to_csv(OUT / "posthoc_shared_time.csv", index=False)
print(T.round(5).to_string(index=False))
