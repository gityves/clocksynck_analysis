"""A632, part 2, post hoc: fits on what `post632.py store` keeps; no assumption that organs share the same part of their day or that atlases have rhythms of one size.

In organ o the cells' slopes fit prediction p by T_p = a M[p, shared] + b M[p, own organ]: M is the worth of p, in GTEx donors and organs that did not make it, against the day that the cell
type has in other organs, and against its day in o itself. b: the cells hold the organ's day as whole tissue shows it; a: they hold only what the cell type shares with other organs.
phi = b / (a + b): 1, the organ's own part is in the cells as far as the shared one; 0, it is not. One (a, b) per organ, then the mean over organs (random effects).

    python fit632.py          # ../output/post/{planted_fit,organs,summary}.csv"""
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

POST = Path(__file__).resolve().parents[1] / "output/post"
G, C, O = 0, 1, 2


def worth(units, smooth):
    """F of every unit: predictions x (shared, own organ). smooth: 'unit' its own M; 'organ' one rule per organ (M on P over its cell types); 'all' one rule for all."""
    out = {}
    key = dict(unit=lambda i, u: i, organ=lambda i, u: u["organ"] or "none", all=lambda i, u: u["has_own"])[smooth]
    groups = {}
    for i, u in enumerate(units):
        groups.setdefault(key(i, u), []).append(i)
    for g in groups.values():
        k = units[g[0]]["index"]
        l = [x for x in k if x != G]                                                   # predictions kept: the cell type in other organs, the own organ
        P = sum(units[i]["P"].sum(0)[np.ix_(l, l)] / units[i]["w"] for i in g)
        M = sum(units[i]["M"].sum(0)[np.ix_(l, [C, O])] / units[i]["w"] for i in g)
        if smooth == "unit":
            out[g[0]] = units[g[0]]["M"].sum(0)[np.ix_(l, [C, O])]
            continue
        rule = np.linalg.solve(P + 1e-6 * np.trace(P) * np.eye(len(l)), M)
        for i in g:
            out[i] = units[i]["P"].sum(0)[np.ix_(l, l)] @ rule
    return [out[i] for i in range(len(units))]


def organs(units, T0, smooth="organ", by="organ"):
    """Per organ (or atlas): a, b, their covariance under exchanged donors."""
    F, rows = worth(units, smooth), []
    names = sorted({(u[by] or u["atlas"]) for u in units})
    for o in names:
        N, r = np.zeros((2, 2)), np.zeros(2)
        own = False
        for A in sorted({u["atlas"] for u in units if (u[by] or u["atlas"]) == o}):
            I = [i for i, u in enumerate(units) if u["atlas"] == A]
            pick = [[units[i]["index"].index(x) for x in units[i]["index"] if x != G] for i in I]
            f, t = np.concatenate([F[i] for i in I]), np.concatenate([units[i]["T"][p] for i, p in zip(I, pick)])
            t0 = np.concatenate([T0[i][:, p] for i, p in zip(I, pick)], 1)
            ok = np.isfinite(t) & np.isfinite(t0).all(0) & (t0.std(0) > 0)
            S = np.cov(t0[:, ok].T).reshape(ok.sum(), ok.sum())
            W = np.linalg.inv(.9 * S + .1 * np.diag(np.diag(S)))
            N, r, own = N + f[ok].T @ W @ f[ok], r + f[ok].T @ W @ t[ok], own or units[I[0]]["has_own"]
        if own:
            V = np.linalg.inv(N + 1e-9 * np.trace(N) * np.eye(2))
            a, b = V @ r
            rows.append(dict(organ=o, own=True, a=a, b=b, va=V[0, 0], vb=V[1, 1], cab=V[0, 1]))
        else:
            rows.append(dict(organ=o, own=False, a=r[0] / N[0, 0], b=0.0, va=1 / N[0, 0], vb=np.nan, cab=np.nan))
    return pd.DataFrame(rows)


def pooled(x, v):
    """DerSimonian and Laird: (mean, error, spread between organs)."""
    x, v = np.asarray(x, float), np.asarray(v, float)
    w = 1 / v
    m = np.sum(w * x) / np.sum(w)
    q, c = np.sum(w * (x - m) ** 2), np.sum(w) - np.sum(w**2) / np.sum(w)
    tau = max((q - len(x) + 1) / c, 0)
    w = 1 / (v + tau)
    return float(np.sum(w * x) / np.sum(w)), float(np.sqrt(1 / np.sum(w))), float(np.sqrt(tau))


def summary(t):
    q = t[t.own]
    b, se, sb = pooled(q.b, q.vb)
    s, ss, _ = pooled(q.a + q.b, q.va + q.vb + 2 * q.cab)
    a, sa, _ = pooled(q.a, q.va)
    return dict(b=b, se_b=se, spread_b=sb, a=a, se_a=sa, sum=s, se_sum=ss, phi=b / s if abs(s) > 1e-6 else np.nan)


if __name__ == "__main__":
    P = pickle.load(open(POST / "planted.pkl", "rb"))
    rows = []
    for smooth in ("unit", "organ", "all"):
        for r in P:
            rows.append(dict(smooth=smooth, case=r["case"], seed=r["seed"], **summary(organs(r["units"], [u["T0"] for u in r["units"]], smooth))))
    p = pd.DataFrame(rows)
    p.to_csv(POST / "planted_fit.csv", index=False)
    print(p.groupby(["smooth", "case"], sort=False)[["a", "b", "se_b", "sum", "phi"]].agg(["mean", "std"]).round(2).to_string())
    R = pickle.load(open(POST / "real.pkl", "rb"))
    T0 = [u["T0"] for u in R[0]]
    out = []
    for smooth in ("unit", "organ", "all"):
        t = organs(R[0], T0, smooth)
        J = [organs(x, T0, smooth) for x in R[1:]]
        n = len(J)
        sd = lambda c: np.sqrt((n - 1) / n * sum((j[c] - np.mean([k[c] for k in J], 0)) ** 2 for j in J))      # noqa: E731  GTEx donors left out
        t["gtex_a"], t["gtex_b"] = sd("a"), sd("b")
        s, S = summary(t), pd.DataFrame([summary(j) for j in J])
        s.update({f"gtex_{c}": float(np.sqrt((n - 1) / n * ((S[c] - S[c].mean()) ** 2).sum())) for c in ("a", "b", "sum")})
        out.append(dict(smooth=smooth, **s))
        print(smooth, "\n", t.assign(se_a=t.va**.5, se_b=t.vb**.5)[["organ", "own", "a", "se_a", "gtex_a", "b", "se_b", "gtex_b"]].round(2).to_string(index=False))
        t.assign(smooth=smooth).to_csv(POST / f"organs_{smooth}.csv", index=False)
    pd.DataFrame(out).to_csv(POST / "summary.csv", index=False)
    print(pd.DataFrame(out).round(2).to_string(index=False))
