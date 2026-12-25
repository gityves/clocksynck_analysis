"""A613, descriptive (not registered): which processes (50 Hallmark gene sets) do the common and the own parts of the organs' daily programmes belong to?

Weighted mean of a programme over the genes of a set, minus the mean of all genes; null as in a613.py (states exchanged between donors, made as large as the
programme itself, because genes cycle for reasons other than the set).

    python processes.py       # ../output/{processes_common,processes_organs}.csv
"""
import warnings

import a613 as F
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

import atlas as T
from common.paths import DATA

N = 1000


def sets(genes, least=15):
    """sets x genes, rows sum to 1 over the weights later; names without the prefix."""
    at, out = {g: i for i, g in enumerate(genes)}, {}
    for line in open(DATA / "reference/h.all.v2024.1.Hs.symbols.gmt"):
        name, _, *g = line.rstrip("\n").split("\t")
        k = [at[x] for x in g if x in at]
        if len(k) >= least:
            out[name.replace("HALLMARK_", "").replace("_", " ").lower()] = np.isin(np.arange(len(genes)), k)
    return pd.DataFrame(out).T


def main():
    warnings.filterwarnings("ignore")
    F.limit_threads(8)
    rng = np.random.default_rng([F.SEED, 1])
    Z = T.load(groups=(), elsewhere=False)
    con = T.contexts_of([T.with_(t, states=t.states[:1]) for t in Z["sudden"]], Z["genes"])
    S, w = F.Slopes(con, Z["organs"], Z["genes"]), F.gene_weights(con, Z["genes"])
    M = sets(Z["genes"])
    m = M.to_numpy(float) * w
    m = m / m.sum(1, keepdims=True) - w / w.sum()                                      # mean of the set minus the mean of all genes
    size = lambda P: np.average((P - np.average(P, axis=-1, weights=w)[..., None]) ** 2, axis=-1, weights=w).mean(-1)      # noqa: E731
    P = F.parts(S.beta(), w)
    A, null, scale = P @ m.T, [], []
    for _ in range(N):
        Q = F.parts(S.beta(rng), w)
        null.append(Q @ m.T)
        scale.append(size(Q))
    null = np.stack(null)
    sd, more = null.std(0), np.maximum(size(P) / np.mean(scale, 0), 1)[:, None]
    z2, z0 = np.sum((A / sd) ** 2, 1), np.sum((null / sd) ** 2, 2)
    p = (1 + np.sum(z0 >= z2 / more, 0)) / (1 + N)
    out = [pd.DataFrame(dict(part=part, process=M.index, genes=M.sum(1).to_numpy(), size=np.hypot(A[i, 0], A[i, 1]), peak_h=T.hours(np.angle(A[i, 0] + 1j * A[i, 1])), z2=z2[i], p=p[i])) for i, part in enumerate(["common", *Z["organs"]])]
    c, o = out[0], pd.concat(out[1:], ignore_index=True)
    for t in (c, o):
        t["q"] = multipletests(t.p, method="fdr_bh")[1]
    c.sort_values("p").to_csv(F.OUT / "processes_common.csv", index=False)
    o.sort_values("p").to_csv(F.OUT / "processes_organs.csv", index=False)
    pd.set_option("display.width", 200)
    print(c.sort_values(["p", "z2"], ascending=[True, False]).head(20).round(3).to_string(index=False))
    print(o[o.q < .1].sort_values(["part", "p"]).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
