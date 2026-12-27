"""A625, post hoc: is it the kind of cell or the gene that sets the hour in living tissue? Genes that one kind of cell makes in the living tissue, against (a) organs
where the same kind of cell makes them and (b) organs where other cells make them (its share < 0.1). Same genes in (a) and (b).

    python same_or_other.py      # ../output/posthoc_same_or_other.csv

Share kept = sum w learned . living / sum w learned . read, learned and read reference slopes from different donors (five folds), so a noisy reference does not make
the share small. Errors: volunteers left out one by one and donors of the reference left out in 20 groups, added."""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import living as V  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

KEEP = {}


def slopes(P, i, folds, without):
    k = (i, folds, without)
    if k not in KEEP:
        c = P.cells(list(folds), without)
        b, _, S, v = P.beta(i, c)
        Si = np.linalg.inv(S)
        KEEP[k] = b, v * np.trace(Si @ P.hh[i][c].sum(0) @ Si)
    return KEEP[k]


def rules(P, sets):
    """Per set and cell type: its genes and, for (a) and (b), the tissues and genes that count."""
    out = {}
    for s in sets:
        here = P.atlas.common[V.MAP[s.organ]]
        for c in (c for c in V.CELLS if c in here):
            made = here[c].reindex(s.genes).fillna(0).to_numpy() >= V.MAKES
            use = [[], []]
            n = np.zeros((2, len(s.genes)), int)
            for i, t in enumerate(P.names):
                if P.organ[i] == s.organ or c not in P.atlas.common[t]:
                    continue
                at = P.genes[i].get_indexer(s.genes)
                share = P.atlas.common[t][c].reindex(s.genes).to_numpy()
                for r, ok in enumerate((share >= V.MAKES, share < .1)):
                    ok = ok & (at >= 0) & made
                    use[r].append((i, at, ok))
                    n[r] += ok
            j = np.flatnonzero((n > 0).all(0))
            if len(j) >= 5:
                out[s.name, c] = j, [[(i, at[j], ok[j]) for i, at, ok in u if ok[j].any()] for u in use]
    return out


def mean(P, use, n, folds, without):
    num, den = np.zeros((2, n)), np.zeros(n)
    for i, at, ok in use:
        b, noise = slopes(P, i, folds, without)
        num[:, ok] += b[:, at[ok]] / noise[at[ok]]
        den[ok] += 1 / noise[at[ok]]
    return num / den, 1 / den


def kept(P, sets, R, without=None, keep=None, only=None):
    """2 (same, other) x cell types."""
    num, den = (np.zeros((2, len(V.CELLS))) for _ in range(2))
    folds = range(P.n_folds)
    for s in sets:
        b, v = s.slopes(keep=None if keep is None else keep[s.name])
        for m, c in enumerate(V.CELLS):
            if (s.name, c) not in R or (only and s.organ not in only):
                continue
            j, use = R[s.name, c]
            for r in (0, 1):
                for f in folds:
                    learn, var = mean(P, use[r], len(j), tuple(x for x in folds if x != f), without)
                    learn = V.shrink(learn, var)
                    num[r, m] += np.sum(np.sum(learn * b[:, j], 0) / v[j])
                    den[r, m] += np.sum(np.sum(learn * mean(P, use[r], len(j), (f,), without)[0], 0) / v[j])
    return num / den


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(4)
    P, sets = V.setup()
    R = rules(P, sets)
    full = kept(P, sets, R)
    d = np.stack([kept(P, sets, R, without=g) for g in range(P.n_groups)])
    parts = [("donors", d)]
    for g in dict.fromkeys(s.people for s in sets):
        who = sorted(set(np.concatenate([s.person for s in sets if s.people == g])))
        parts.append((g, np.stack([kept(P, sets, R, keep={s.name: (s.person != w) | (s.people != g) for s in sets}) for w in who])))
    var = sum((len(x) - 1) / len(x) * np.sum((x - x.mean(0)) ** 2, 0) for _, x in parts)
    vdiff = sum((len(x) - 1) / len(x) * np.sum(((x[:, 0] - x[:, 1]) - (x[:, 0] - x[:, 1]).mean(0)) ** 2, 0) for _, x in parts)
    names = {s.name: s for s in sets}
    rows = [dict(cell=c, genes=len(set().union(*[set(names[k[0]].genes[v[0]]) for k, v in R.items() if k[1] == c])), same_cells=full[0, m], same_se=np.sqrt(var[0, m]), other_cells=full[1, m], other_se=np.sqrt(var[1, m]),
                 difference=full[0, m] - full[1, m], difference_se=np.sqrt(vdiff[m])) for m, c in enumerate(V.CELLS)]
    t = pd.DataFrame(rows)
    t.to_csv(V.OUT / "posthoc_same_or_other.csv", index=False)
    print(t.round(3).to_string(index=False))
    for o in ("skin", "muscle", "fat"):
        k = kept(P, sets, R, only=[o])
        print(o, {c: (round(float(k[0, m]), 2), round(float(k[1, m]), 2)) for m, c in enumerate(V.CELLS)})
