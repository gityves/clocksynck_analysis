"""A628, post hoc (design, no new hypothesis): would more people narrow the human answer, or only more organs?

1. The 20 groups of donors are drawn down to a half and a quarter, slope and interval read again. Squared half-width = organs + people / share of the donors, so the
   line through a quarter, a half and all of them, taken to unlimited donors, says what is left when only the number of organs limits the answer.
2. Part of the differences between organs that other people reproduce: covariance over organs of the sizes read in two halves of the donors / whole variance.
3. The lead of A630 with people who share nobody but died in the same way: one kind of cell read in one half of the donors, the other in the other half.

    python people_or_organs.py [--draws 20]      # ../output/people_{width,scatter,agree}.csv
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A630_cells_agree/scripts")]
import loud as Q  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import agree as A  # noqa: E402
import power628 as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, READINGS = HERE.parents[1] / "output", ("between", "change", "both")


def strengths(M, G, part):
    """`loud.strengths` from a part of the donors."""
    pair = [g.strength(p) for g, p in zip(G.values(), part)]
    x, e = (np.stack([M.by_organ(g.names, v[j]) for g, v in zip(G.values(), pair)]) for j in (0, 1))
    c = x - x[:, np.isfinite(x).all(0)].mean(1, keepdims=True)
    n = np.maximum(np.isfinite(c).sum(0), 1)
    return dict(between=Q.calibrated(np.where(np.isfinite(c).any(0), np.nansum(c, 0) / n, np.nan), np.sqrt(np.nansum(e**2, 0)) / n), change=Q.calibrated(x[1] - x[0], np.sqrt((e**2).sum(0))))


def read(M, G, part, perm):
    """({reading: (estimate, half-width)}, curves of every kind of cell) from the groups of donors in `part` (one entry per manner of death; None: all)."""
    at = {id(g): p for g, p in zip(G.values(), part)}
    S = {c: Q.sizes(M, G, c, lambda g, i, k: g.squares(i, at[id(g)], k)) for c in M.cells}
    x = strengths(M, G, part)
    B = {h: (x[h], [S[c].__dict__[h] for c in M.cells], Q.TAU[h]) for h in ("between", "change")}
    out = {}
    for h in READINGS:
        est, lo, hi, _ = Q.Slope([B[h]] if h != "both" else list(B.values()), perm).read()
        out[h] = est, (hi - lo) / 2
    return out, S


def size(S, what):
    """Kinds x organs: expected log size under a weak prior."""
    c = np.stack([S[k].state[what] if isinstance(what, int) else getattr(S[k], what) for k in S])
    return np.where(np.isfinite(c).all(-1), A.middle(np.where(np.isfinite(c), c, 0))[0], np.nan)


def covariance(a, b):
    k = np.isfinite(a) & np.isfinite(b)
    return np.cov(a[k], b[k])[0, 1]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=20)
    n = ap.parse_args().draws
    warnings.filterwarnings("ignore")
    limit_threads(6)
    t0 = time.time()
    G, M = P.load("gtex")
    rng = np.random.default_rng([628, 631])
    perm = Q.exchanges(len(M.organs), 1999, rng)
    perms = [Q.exchanges(len(M.organs), 9999, rng) for _ in M.cells]
    whole, S = read(M, G, [None, None], perm)
    width, halves, T = [dict(share=1.0, draw=0, reading=h, est=v[0], half_width=v[1]) for h, v in whole.items()], [], {}
    for r in range(n):
        p = [np.random.default_rng([628, 631, r, j]).permutation(g.P.n_groups) for j, g in enumerate(G.values())]
        pair = []
        for share, cuts in ((.5, ((0, 10), (10, 20))), (.25, ((0, 5), (5, 10), (10, 15), (15, 20)))):
            for k, (a, b) in enumerate(cuts):
                f, s = read(M, G, [q[a:b] for q in p], perm)
                width += [dict(share=share, draw=10 * r + k, reading=h, est=v[0], half_width=v[1]) for h, v in f.items()]
                pair += [s] if share == .5 else []
        halves.append(pair)
        for j, g in enumerate(G):                                                      # one kind of cell in one half of the donors, the other in the other half
            C_ = [np.stack([s[c].state[j] for c in M.cells]) for s in pair]
            T.setdefault(g, []).append(A.pairs(C_[0], C_[1], perms))
        print(f"{time.time() - t0:.0f} s: draw {r + 1}", flush=True)
    w = pd.DataFrame(width)
    w.to_csv(OUT / "people_width.csv", index=False)
    m = w.assign(sq=w.half_width**2).groupby(["reading", "share"]).agg(sq=("sq", "mean"), est=("est", "mean"), between_draws=("est", "std")).reset_index()
    for h, q in m.groupby("reading"):
        b, a = np.polyfit(1 / q.share, q.sq, 1)
        b2, a2 = np.polyfit(1 / q.share[q.share >= .5], q.sq[q.share >= .5], 1)
        print(h, {f"{s:.2f} of the donors": round(float(np.sqrt(v)), 3) for s, v in zip(q.share, q.sq)}, "unlimited donors:", round(float(np.sqrt(max(a, 0))), 3), "(half and all only:", round(float(np.sqrt(max(a2, 0))), 3), ")")
    rows = []
    for what, name in (("between", "organs, both manners of death"), (0, "sudden deaths"), (1, "intensive care"), ("change", "change in intensive care")):
        full = size(S, what)
        a, b = (np.stack([size(q[j], what) for q in halves]) for j in (0, 1))
        for i, c in enumerate([*M.cells, "mean of the four"]):
            pick = (lambda z: z[i]) if i < len(M.cells) else (lambda z: np.nanmean(z - np.nanmean(z, 1, keepdims=True), 0))      # noqa: B023
            v = np.nanvar(pick(full), ddof=1)
            rows.append(dict(reading=name, cell=c, organs=int(np.isfinite(pick(full)).sum()), sd=np.sqrt(v), reproduced=np.mean([covariance(pick(u), pick(z)) for u, z in zip(a, b)]) / v))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "people_scatter.csv", index=False)
    print(s.round(2).to_string())
    g = pd.DataFrame([dict(what=f"{k}: one kind of cell in one half of the donors, the other in the other half", p=A.read(np.mean(t, 0))) for k, t in T.items()])
    g.to_csv(OUT / "people_agree.csv", index=False)
    print(g.to_string(), f"\n{time.time() - t0:.0f} s")
