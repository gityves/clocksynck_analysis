"""A506 pre-scoring diagnostic (seed 0, not the registered seed): bias of the single-compartment delta estimators on
correct shapes (true delta 0) and on 1 / 3 reversed genes, by n and window, 20 replicates per cell, no bootstrap."""
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import FactorAnalysis

import a506 as A

warnings.filterwarnings("ignore")
A._init()
g, C, P = A._G["g"], A._G["C"], A._G["P"]
rows = []
for shape in ("correct", "reversed1", "reversed3"):
    for w in A.WINDOWS:
        for n in (40, 70, 300, 2000):
            for rep in range(20):
                rng = np.random.default_rng([0, A.SHAPES.index(shape), n, rep])
                s, gn = A.draw_shape(shape, rng, g, A._G["panel"])
                X = A.shape_X(g, s, gn)
                c, m, d = A.simulate(g, X, A.WINDOWS[w], n, rng, gc=False)
                x = A.log_centred(c, d)
                fa = FactorAnalysis(3, random_state=0).fit(x)
                L, M = fa.components_.T, np.cov(x.T) - np.diag(fa.noise_variance_)
                rows.append(dict(shape=shape, window=w, n=n, rep=rep, true_delta=A.delta_of(X @ A._G["cov"][w] @ X.T, C, P),
                                 delta_LL=A.delta_of(L @ L.T, C, P),
                                 delta_trace=np.sqrt(np.clip(1 - np.trace(P @ M) / np.trace(C @ M @ C), 0, 1)),
                                 clock_var_share=np.trace(C @ X @ A._G["cov"][w] @ X.T @ C) / np.trace(C @ np.cov(x.T) @ C)))
out = Path(__file__).resolve().parents[1] / "output"
out.mkdir(exist_ok=True)
r = pd.DataFrame(rows)
r.to_csv(out / "diag_bias.csv", index=False)
print(r.groupby(["shape", "window", "n"])[["true_delta", "delta_LL", "delta_trace", "clock_var_share"]].median().round(3).to_string())
