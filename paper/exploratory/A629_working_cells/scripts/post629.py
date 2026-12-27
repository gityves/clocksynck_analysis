"""A629, POST HOC (written after its result was seen): the same slope for an organ as a whole, and for genes that everybody makes against genes of the working cells.

    python post629.py      # ../output/post_slopes.csv

any gene                       all expressed genes, whoever makes them (300 drawn per organ): does an organ with a stronger clock have a louder day at all
genes everybody makes          no kind of cell makes half of the mRNA (`A628 post628.everybody`)
everybody's minus working      and minus supporting (A628), organ by organ, on the same exchanges
"""
import sys
import warnings
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import work as W  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import post628 as B  # noqa: E402

Q, P, S, OUT, N, ANY, PER = W.Q, W.P, W.S, W.OUT, 9999, "any gene", 300


def any_gene(M, atlas, G):
    """`post628.everybody` without its rule on makers, PER genes drawn per organ."""
    E = B.everybody(G, M, SimpleNamespace(common={t: s * 0 for t, s in atlas.common.items()}))      # shares 0: no gene has a main maker
    w = E.share[B.ALL]
    has, rng, keep = w.notna().T.groupby(np.array(M.organ)).any().T, np.random.default_rng(629), set()
    for o in has:
        g = has.index[has[o]]
        keep |= set(rng.choice(g, min(PER, len(g)), replace=False))
    E.share[B.ALL] = w[w.index.isin(keep)]
    return E


def main():
    rows, whole = [], {}
    for j, data in enumerate(P.SETS):
        G, M, E = W.load(data)
        atlas = G["sudden"].P.atlas if data == "gtex" else G[data].atlas
        x, perm = Q.strengths(M, G), Q.exchanges(len(M.organs), N, S.rng(6290, j))
        plain, own = (lambda g, i, k: g.squares(i, None, None)), (lambda g, i, k: g.squares(i, None, k))      # noqa: E731
        A, V = any_gene(M, atlas, G), B.everybody(G, M, atlas)
        C_ = {ANY: Q.sizes(A, G, B.ALL, plain), "genes everybody makes": Q.sizes(V, G, B.ALL, plain), W.WORK: Q.sizes(E, G, W.WORK, own)}
        hows = ["between", "change"] if data == "gtex" else ["between"]
        reads = {n: (lambda h, s=s: getattr(s, h), 1) for n, s in C_.items()}
        reads["everybody's minus working cells'"] = (lambda h: Q.contrast(getattr(C_["genes everybody makes"], h), getattr(C_[W.WORK], h))), np.sqrt(2)      # noqa: B023
        for name, (curve, tau) in reads.items():
            b = {h: (x[h], [curve(h)], Q.TAU[h] * tau) for h in hows}
            for h in hows + (["both"] if len(hows) == 2 else []):
                t = Q.Slope([b[k] for k in hows if h in (k, "both")], perm)
                rows.append(S.row(t, data=data, reading=h, what=name))
                whole[data, "both" if data == "gtex" else "between", name] = t         # the last one is kept: both, or between
        print(data, len(A.share[B.ALL]), "genes drawn", flush=True)
    for name in reads:
        g, b, m = whole["gtex", "both", name], whole["baboon", "between", name], whole["mouse", "between", name]
        rows += [S.row(b + m, data="animals", reading="between", what=name), S.row(g + b + m, data="all three", reading="both", what=name)]
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "post_slopes.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    W.limit_threads(8)
    main()
