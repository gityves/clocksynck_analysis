"""Outputs of a lesion against two clocks at once: its own, and that of the same person's uninvolved sample (paired cohorts of A615).

    score_lesion = a . (clock of the lesion) + b . (clock of the uninvolved sample) + rest          and the reverse for the uninvolved sample

for the common and the own part of the organ's programme (yardstick of A612), the errors of both clocks taken out. a, b: complex, 1 = as in sudden deaths.
The two samples share no library, so nothing technical of one sample can make b; a has that problem.

    python two_clocks.py       # exploratory (post hoc, A616): ../output/two_clocks{,_series}.csv; check on a known truth: power_two_clocks.py
"""
import sys
import warnings

import a616 as P
import numpy as np
import pandas as pd

from common import gene_link as L

D, T, C, NAMES = P.D, P.T, P.C, ("own_clock", "other_clock")


def moments(h, c, Y, W, lesion=True, exchange=None):
    """Equations for (a, b) x (common, own), complex: draws x 8 x 8, draws x 8. W: draws x persons; exchange: draws x persons, whose uninvolved clock a
    person gets (None: their own)."""
    R = L.Reading(c, Y, h.organ)
    ref = R.reference()[0][0]                                                          # (common, own) x programmes x 2 x 2
    at = {(u, a): i for i, (u, a) in enumerate(zip(h.unit, h.case))}
    ids = sorted({u for u in h.unit if (u, True) in at and (u, False) in at})
    mine, other = (np.array([at[u, a] for u in ids]) for a in (lesion, not lesion))
    partner = np.full(len(h.unit), -1)
    partner[mine], partner[other] = other, mine
    swapped = c.project(np.where((partner >= 0)[:, None], c.h[0][partner], 0))
    x, e, q, N = np.concatenate([c.h[0][mine], swapped[mine]], 1), R.e[mine], c.q[mine], np.kron(np.eye(2), c.noise[0])
    if exchange is not None:
        x = np.concatenate([np.broadcast_to(x[:, :2], (len(exchange), *x[:, :2].shape)), x[:, 2:][exchange]], 2)
    else:
        x = np.broadcast_to(x, (len(W), *x.shape))
    x = x - (np.einsum("dn,dna->da", W, x) / W.sum(1, keepdims=True))[:, None]
    S = np.einsum("dn,dna,dnb->dab", W, x, x) - (W @ q)[:, None, None] * N
    M = np.einsum("dn,dna,npy->dpay", W, x, e, optimize=True)[:, :2]                   # draws x programmes x 4 x 2
    size, A = np.einsum("dn,dna->d", W, x**2), []
    for j in (0, 1):
        for p in (0, 1):
            for G in (ref[p, :2], L.J @ ref[p, :2]):
                A.append(np.einsum("dax,qxy->dqay", S[:, :, 2 * j:2 * j + 2], G))
    A = np.stack(A, 1)                                                                 # draws x unknowns x programmes x 4 x 2
    return np.einsum("duqay,dvqay,q->duv", A, A, R.scale[:2], optimize=True) / size[:, None, None], np.einsum("duqay,dqay,q->du", A, M, R.scale[:2], optimize=True) / size[:, None]


def solve(E):
    """draws x (own clock, other clock) x (common, own), complex, over the cohorts of the list."""
    x = np.linalg.solve(sum(e[0] for e in E), sum(e[1] for e in E)[..., None])[..., 0]
    return (x[:, ::2] + 1j * x[:, 1::2]).reshape(-1, 2, 2)


def weights(h, n, seed, exchange=False):
    m = len({u for u in h.unit if h.case[h.unit == u].any() and (~h.case[h.unit == u]).any()})
    rng = np.random.default_rng([P.SEED, 17, *seed])
    if exchange:
        return np.ones((n, m)), np.stack([rng.permutation(m) for _ in range(n)])
    return np.r_[np.ones((1, m)), rng.multinomial(m, np.ones(m) / m, size=n)].astype(float), None


def table(cohorts, cs, Y, n, lesion=True):
    """Pooled fit of a set of paired cohorts: values, intervals (persons resampled), p of b (clocks of the uninvolved sample exchanged between persons)."""
    E = [moments(h, c, Y, weights(h, n, (i,))[0], lesion) for i, (h, c) in enumerate(zip(cohorts, cs))]
    X = [moments(h, c, Y, ones, lesion, who) for i, (h, c) in enumerate(zip(cohorts, cs)) for ones, who in [weights(h, n, (i, 1), True)]]
    k, null, out = solve(E), solve(X), {}
    for p, part in enumerate(("common", "own")):
        for j, name in enumerate(NAMES):
            v = k[:, j, p].real
            lo, hi = L.interval(v)
            out |= {f"{part}_{name}": v[0], f"{part}_{name}_lo": lo, f"{part}_{name}_hi": hi}
        out[f"{part}_other_clock_p"] = (1 + np.sum(null[:, 1, p].real >= k[0, 1, p].real)) / (len(null) + 1)
    d = (k[:, 1] - k[:, 0]).real                                                       # other minus own clock: common, own
    for name, v in (("own_other_minus_own_clock", d[:, 1]), ("parts_differ", d[:, 1] - d[:, 0])):
        lo, hi = L.interval(v)
        out |= {name: v[0], f"{name}_lo": lo, f"{name}_hi": hi}
    return out, [solve([e])[0] for e in E]


def main(n=2000):
    warnings.filterwarnings("ignore")
    P.limit_threads(8)
    Z = P.prepare()
    Y, off = T.yardstick(P._Z["sudden"], Z["genes"]), Z["offset"]
    hs = [h for h in P._Z["cohorts"] if h.pairs and D.readable(D.read_clock(h, C.CLOCK, 0.0), h)]
    rows, series = [], []
    for name, inside in (("psoriasis", lambda h: h.cls == "psoriasis"), ("atopic dermatitis", lambda h: h.cls == "atopic dermatitis"), ("other inflamed skin", lambda h: h.organ == "skin" and h.cls not in ("psoriasis", "atopic dermatitis") and not h.tumour),
                         ("lesions of other organs", lambda h: h.organ != "skin" and not h.tumour), ("tumours", lambda h: h.tumour)):
        g = [h for h in hs if inside(h)]
        cs = [D.read_clock(h, C.CLOCK, off[h.organ]) for h in g]
        for lesion in (True, False) if g else ():
            r, per = table(g, cs, Y, n, lesion)
            rows.append(dict(set=name, outputs_of="lesion" if lesion else "uninvolved", cohorts=len(g), persons=sum(int(h.case.sum()) for h in g), **r))
            series += [dict(set=name, outputs_of=rows[-1]["outputs_of"], cohort=h.name, persons=int(h.case.sum()), **{f"{part}_{nm}": k[j, p].real for p, part in enumerate(("common", "own")) for j, nm in enumerate(NAMES)}) for h, k in zip(g, per)]
        D.log(name, len(g), "paired cohorts")
    pd.DataFrame(rows).to_csv(P.OUT / "two_clocks.csv", index=False)
    pd.DataFrame(series).to_csv(P.OUT / "two_clocks_series.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(pd.DataFrame(rows).round(3).T.to_string())
    print(pd.DataFrame(series).query("set == 'psoriasis' or set == 'atopic dermatitis'").round(2).to_string(index=False))


if __name__ == "__main__":
    main()
