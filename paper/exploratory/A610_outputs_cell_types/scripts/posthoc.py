"""A610, shown after scoring (POST HOC, descriptive).
1. alikeness of two atlases' profiles by organ and cell type (same organ, other donors = the most that can be expected)
2. are bulk outputs more specific to one cell type than other genes of the same level?

    python posthoc.py      # ../output/posthoc_{alike,specific}.csv
"""
import warnings

import numpy as np
import pandas as pd
from a610 import CORE, OUT, TISSUES, C, I, programmes
from clocksync.config import limit_threads

warnings.filterwarnings("ignore")
limit_threads(4)
p = pd.read_csv(OUT / "alike_pairs.csv")
p = p[(p.strength_a > 0) & (p.strength_b > 0)]
rows = []
for scope, q0 in (("four core types", p[p.family_a.isin(CORE) & p.family_b.isin(CORE)]), ("all cell types", p)):
    for (ax, o, t), q in q0.groupby(["axes", "same_organ", "same_type"]):
        n = np.sqrt(q.strength_a * q.strength_b) * q.weight
        at = q.atlas_a + "|" + q.atlas_b
        rng, v = np.random.default_rng(1), []
        g = pd.DataFrame(dict(a=q["product"] * q.weight, b=n)).groupby(at.to_numpy()).sum()
        for _ in range(2000):                                                          # pairs of atlases resampled
            k = rng.integers(0, len(g), len(g))
            v.append(g.a.to_numpy()[k].sum() / g.b.to_numpy()[k].sum())
        rows.append(dict(scope=scope, axes=ax, same_organ=o, same_type=t, pairs=len(q), atlas_pairs=len(g), alike=g.a.sum() / g.b.sum(), lo=np.quantile(v, .025), hi=np.quantile(v, .975)))
A = pd.DataFrame(rows)
A.to_csv(OUT / "posthoc_alike.csv", index=False)
print(A.round(3).to_string(index=False))

own, shared = programmes()
rows = []
for t, a in TISSUES.items():
    full = I.table(a)
    genes = [c for c in full.columns if c not in I.META and not c.startswith("cov_")]
    s = full.groupby("compartment")[genes].sum()
    s = s[full.groupby("compartment").n_cells.sum() >= 500]
    cpm = s.div(s.sum(1), axis=0) * 1e6
    v = np.sort(cpm.to_numpy(), 0)
    fold = pd.Series(np.log2((v[-1] + 1) / (np.median(v, 0) + 1)), index=genes)      # highest cell type over the median one
    lev = np.log(cpm.mean() + 1)
    pool = lev[[g for g in genes if g not in C.EXCLUDED and g not in own[t].index and lev[g] > np.log(5)]].sort_values()
    G = [g for g in own[t].index if g in pool.index or (g in lev.index and lev[g] > np.log(5))]
    rng = np.random.default_rng(2)
    pos = np.searchsorted(pool.to_numpy(), lev[G].to_numpy())
    m = [fold[pool.index[np.clip(pos + rng.integers(-60, 61, len(pos)), 0, len(pool) - 1)]].median() for _ in range(1000)]
    rows.append(dict(tissue=t, outputs=len(G), log2_top_over_median=fold[G].median(), matched=np.median(m), matched_lo=np.quantile(m, .025), matched_hi=np.quantile(m, .975)))
S = pd.DataFrame(rows)
S.to_csv(OUT / "posthoc_specific.csv", index=False)
print(S.round(2).to_string(index=False))
