"""A613 (registered in paper/docs/registered_experiments.md): which factors stand behind the common and the own part of the organs' daily programmes?

Slope of every gene on the body's clock, per organ, regressed on what binds its start site (ChIP-Atlas, ridge): the daily activity of a factor.
Null: states exchanged between donors, whole donors at a time. That is the noise of donors only; genes also cycle for reasons that binding does not
hold, and by chance those go along with some factor. So the null is as large as what binding leaves unexplained of the real programme (`unexplained`).

    python a613.py       # H613.1 (control) first; the rest only if it holds. ../output/{control.json,tests,factors_common,factors_organs,explained}.csv
"""
import json
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

import atlas as T  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gene_link as L  # noqa: E402
from common import tf_activity as F  # noqa: E402

OUT, SEED, N = HERE.parents[1] / "output", 613, 2000
CLOCK = ("ARNTL", "CLOCK", "NR1D1", "NR1D2", "NFIL3", "DBP", "PER1", "PER2", "PER3", "CRY1", "CRY2")
CUES = ("NR3C1", "CREB1", "CRTC2", "SRF", "HSF1", "FOXO1", "PPARA", "SREBF1", "ATF4")


class Slopes:
    """beta of every organ (mean of its tissues; organs x 2 x genes) for the true states or for states exchanged between donors."""

    def __init__(self, contexts, organs, genes):
        self.c, self.organs, self.genes = contexts, organs, pd.Index(genes)
        self.cols = [c.genes.get_indexer(self.genes) for c in contexts]
        self.donors = np.unique(np.concatenate([c.person for c in contexts]))
        self.n = {o: sum(c.organ == o for c in contexts) for o in organs}

    def beta(self, rng=None):
        out = np.zeros((len(self.organs), 2, len(self.genes)), np.float32)
        to = None if rng is None else dict(zip(self.donors, rng.permutation(self.donors)))
        for c, col in zip(self.c, self.cols):
            h = c.h[0]
            if to is not None:                                                         # another donor of the tissue stands in where donor to[i] is missing
                at = pd.Series(np.arange(len(h)), index=c.person).reindex([to[p] for p in c.person]).to_numpy(copy=True)
                gone = ~np.isfinite(at)
                at[gone] = rng.integers(0, len(h), gone.sum())
                h = c.project(h[at.astype(int)])
            b = np.linalg.solve(h.T @ h - c.q.sum() * c.noise[0], h.T @ c.y)
            k = col >= 0
            out[self.organs.index(c.organ)][:, k] += (b[:, col[k]] / self.n[c.organ]).astype(np.float32)
        return out


def gene_weights(contexts, genes):
    """1 / residual variance of a gene (median over tissues, floor at the lowest fifth)."""
    v = pd.concat([pd.Series((c.y.astype(float) ** 2).sum(0) / (len(c.y) - c.basis.shape[1]), index=c.genes).reindex(genes) for c in contexts], axis=1).median(axis=1).to_numpy()
    return 1 / np.maximum(v, np.quantile(v, .2))


# ---- binding -> activity ---------------------------------------------------------------------------------------------------------------------


def ridge(X, w):
    """Decomposition of the centred, scaled binding table; w: weight of a gene (1 / variance)."""
    r = np.sqrt(w / w.mean())
    Z = (X - np.average(X, axis=0, weights=w)) / np.maximum(X.std(0), 1e-9)
    U, d, Vt = np.linalg.svd(Z * r[:, None], full_matrices=False)
    return U, d, Vt, r


def activity(b, op, lam):
    """... x genes -> ... x factors."""
    U, d, Vt, r = op
    z = (b - np.average(b, axis=-1, weights=r**2)[..., None]) * r
    return ((z @ U) * (d / (d**2 + lam))) @ Vt


def penalty(b, op):
    """Generalised cross-validation over all genes: blind to which factor does it."""
    U, d, _, r = op
    z = ((b - np.average(b, axis=-1, weights=r**2)[..., None]) * r).reshape(-1, b.shape[-1])
    p2, tot, n = np.sum((z @ U) ** 2, 0), np.sum(z**2), z.shape[-1]
    grid = np.geomspace(d[-1] ** 2 + 1e-3, 100 * d[0] ** 2, 60)
    gcv = [(tot - np.sum(p2 * (2 * s - s**2))) / (n - s.sum()) ** 2 for s in (d**2 / (d**2 + v) for v in grid)]
    return float(grid[int(np.argmin(gcv))])


def unexplained(P, A, X, w):
    """Mean square (weights w) of a programme that the activities leave over: ... (over both axes)."""
    Z = (X - np.average(X, axis=0, weights=w)) / np.maximum(X.std(0), 1e-9)
    e = P - np.average(P, axis=-1, weights=w)[..., None] - A @ Z.T
    return np.average(e**2, axis=-1, weights=w).mean(-1)


# ---- the parts of a programme --------------------------------------------------------------------------------------------------------------------


def dot(a, b, w):
    """Weighted product of two programmes, ... x 2 x genes (complex: angle = hours between them)."""
    a, b = a[..., 0, :] + 1j * a[..., 1, :], b[..., 0, :] + 1j * b[..., 1, :]
    return np.sum(w * np.conj(a) * b, -1)


def parts(b, w):
    """organs x 2 x genes -> (1 + organs) x 2 x genes: the common programme (mean over organs), then the own part of every organ."""
    out = [b.mean(0)]
    for o in range(len(b)):
        c = np.delete(b, o, 0).mean(0)
        out.append(b[o] - L.turn(dot(c, b[o], w) / dot(c, c, w).real) @ c)
    return np.stack(out)


def explained(S, X, w, lam, factors, rng, n=20):
    """Squared correlation, free of noise, of a part with what binding predicts for genes left out (tenths of the genes): predictions and programmes
    from two halves of the donors, products only between the halves. Sums over `n` splits; random factors: as many as the clock's."""
    fixed = {"all factors": np.ones(len(factors), bool), "clock factors": np.isin(factors, CLOCK), "cue factors": np.isin(factors, CUES)}
    rows = []
    for r in range(n):
        half = dict(zip(S.donors, rng.permutation(len(S.donors)) % 2))
        P = []
        for v in (0, 1):
            con = [L.copy_rows(c, np.array([half[q] == v for q in c.person])) for c in S.c]
            p = parts(Slopes(con, S.organs, S.genes).beta(), w)
            P.append(p - np.average(p, axis=-1, weights=w)[..., None])
        sets = fixed | {f"{k.sum()} random factors ({name})": np.isin(np.arange(len(factors)), rng.choice(len(factors), k.sum(), replace=False)) for name, k in fixed.items() if name != "all factors"}
        fold = rng.permutation(len(w)) % 10
        for name, cols in sets.items():
            Q = [np.zeros_like(p) for p in P]
            for t in range(10):
                tr = fold != t
                op = ridge(X[tr][:, cols], w[tr])
                left = (X[~tr][:, cols] - np.average(X[tr][:, cols], axis=0, weights=w[tr])) / np.maximum(X[tr][:, cols].std(0), 1e-9)
                for q, p in zip(Q, P):
                    q[..., ~tr] = activity(p[..., tr], op, lam) @ left.T
            for i in range(len(P[0])):
                rows.append(dict(split=r, part="common" if i == 0 else S.organs[i - 1], factors=name, ab=dot(Q[0][i], P[1][i], w).real, ba=dot(Q[1][i], P[0][i], w).real, both=dot(Q[0][i], Q[1][i], w).real, whole=dot(P[0][i], P[1][i], w).real))
    E = pd.DataFrame(rows)
    E["kind"] = np.where(E.part == "common", "common", "own")
    out = []
    for k in ("kind", "part"):
        g = E.groupby([k, "factors"])[["ab", "ba", "both", "whole"]].sum()
        out.append((g.ab * g.ba / (g.both * g.whole)).rename("share").reset_index().rename(columns={k: "part"}))
    return pd.concat(out).drop_duplicates(["part", "factors"])


def activities(S, X, w, n, rng):
    """Activities of all parts with their tests. A: (1 + organs) x 2 x factors; sd: of exchanged states; z2: chi-square against that noise; p_donors: its p;
    p: the null made as large as what binding leaves unexplained."""
    op, P = ridge(X, w), parts(S.beta(), w)
    lam = penalty(P[0], op)
    A, null, left = activity(P, op, lam), [], []
    for _ in range(n):
        Q = parts(S.beta(rng), w)
        null.append(activity(Q, op, lam))
        left.append(unexplained(Q, null[-1], X, w))
    null = np.stack(null)
    sd = null.std(0)
    z2, z0 = np.sum((A / sd) ** 2, 1), np.sum((null / sd) ** 2, 2)                    # parts x factors; draws x parts x factors
    more = np.maximum(unexplained(P, A, X, w) / np.mean(left, 0), 1)[:, None]
    return dict(A=A, sd=sd, z2=z2, null_z2=z0.mean((0, 2)), more=more[:, 0], p_donors=(1 + np.sum(z0 >= z2, 0)) / (1 + n), p=(1 + np.sum(z0 >= z2 / more, 0)) / (1 + n), penalty=lam)


def main():
    warnings.filterwarnings("ignore")
    limit_threads(8)
    rng = np.random.default_rng(SEED)
    Z = T.load(groups=(), elsewhere=True)
    con = T.contexts_of([T.with_(t, states=t.states[:1]) for t in Z["sudden"]], Z["genes"])
    B, organs = F.binding("hg38"), Z["organs"]
    genes = [g for g in Z["genes"] if g in B.index]
    X, factors = B.loc[genes].to_numpy(float), np.array(B.columns)
    S = Slopes(con, organs, genes)
    w = gene_weights(con, genes)
    D = activities(S, X, w, N, rng)
    A, sd, z2, p, lam, op = *(D[k] for k in ("A", "sd", "z2", "p", "penalty")), ridge(X, w)
    T.log("activities done:", len(genes), "genes,", len(factors), "factors, penalty", round(lam))

    size = np.hypot(A[0, 0], A[0, 1])
    R = pd.DataFrame(dict(factor=factors, z2=z2[0], p=p[0], p_donors=D["p_donors"][0], peak_h=T.hours(np.angle(A[0, 0] + 1j * A[0, 1])), activity=size, over_bmal1=size / size[factors == "ARNTL"]))
    R["detectable_over_bmal1"] = np.sqrt(chi2.isf(.05 / len(CUES), 2) * D["more"][0]) * sd[0].mean(0) / size[factors == "ARNTL"]
    R["group"], R["rank"] = np.where(R.factor.isin(CLOCK), "clock", np.where(R.factor.isin(CUES), "cue", "")), R.z2.rank(ascending=False).astype(int)
    R["q"] = multipletests(R.p, method="fdr_bh")[1]
    R.sort_values("z2", ascending=False).to_csv(OUT / "factors_common.csv", index=False)
    k = np.isin(factors, CLOCK)
    sets = np.array([z2[0][rng.choice(len(factors), k.sum(), replace=False)].mean() for _ in range(20000)])
    control = dict(factors=factors[k].tolist(), mean_z2=float(z2[0][k].mean()), random_sets_mean=float(sets.mean()), random_sets_q95=float(np.quantile(sets, .95)), p=float((1 + np.sum(sets >= z2[0][k].mean())) / (1 + len(sets))), exchanged_states=float(D["null_z2"][0]), unexplained_over_noise=float(D["more"][0]), penalty=lam)
    control["passed"] = bool(control["p"] < .05)
    json.dump(control, open(OUT / "control.json", "w"), indent=1)
    print(json.dumps(control, indent=1), flush=True)
    rows = [dict(test="H613.1", what="clock's factors against random sets of factors", value=control["mean_z2"], reference=control["random_sets_mean"], p=control["p"], passed=control["passed"])]
    if not control["passed"]:
        pd.DataFrame(rows).to_csv(OUT / "tests.csv", index=False)
        return

    q = R[R.group == "cue"].set_index("factor")
    for f, ph in zip(q.index, multipletests(q.p, method="holm")[1]):
        rows.append(dict(test="H613.2", what=f, value=q.z2[f], reference=2.0, p=q.p[f], p_holm=ph, peak_h=q.peak_h[f], over_bmal1=q.over_bmal1[f], detectable_over_bmal1=q.detectable_over_bmal1[f], passed=bool(ph < .05)))
    pd.DataFrame([dict(organ=o, factor=f, z2=z2[i + 1, j], p=p[i + 1, j], peak_h=float(T.hours(np.angle(A[i + 1, 0, j] + 1j * A[i + 1, 1, j])))) for i, o in enumerate(organs) for j, f in enumerate(factors)]).to_csv(OUT / "factors_organs.csv", index=False)

    # H613.3: the same organ in baboons and mice (their hours put into the body's time, as in A612)
    scale, M = sd[1:].mean((0, 1)), {}
    H = (A[1:] / scale).reshape(len(organs), -1)
    for name in ("baboon", "mouse"):
        cs = T.contexts_of(Z["elsewhere"][name], Z["genes"])
        here = sorted({c.organ for c in cs})
        G = (activity(parts(Slopes(cs, here, genes).beta(), w)[1:], op, lam) / scale).reshape(len(here), -1)
        cos = (G / np.linalg.norm(G, axis=1, keepdims=True)) @ (H / np.linalg.norm(H, axis=1, keepdims=True)).T
        M[name] = pd.DataFrame(cos, index=here, columns=organs)
        M[name].to_csv(OUT / f"organs_{name}.csv")
    at = {n: np.array([organs.index(o) for o in m.index]) for n, m in M.items()}
    stat = lambda to: np.mean([np.mean(M[n].to_numpy()[np.arange(len(M[n])), to[n]]) for n in M])      # noqa: E731
    s0 = np.array([stat({n: rng.permutation(v) for n, v in at.items()}) for _ in range(10000)])
    p3 = (1 + np.sum(s0 >= stat(at) - 1e-12)) / (1 + len(s0))
    rows.append(dict(test="H613.3", what="same organ in baboons and mice, minus other organs", value=stat(at) - s0.mean(), reference=0.0, p=p3, passed=bool(p3 < .05)))
    for n, m in M.items():
        o = list(m.index)
        rows.append(dict(test="shown", what=f"same organ, {n}: {sum(m.loc[a, o].idxmax() == a for a in o)} of {len(o)} organs match best", value=np.mean([m.loc[a, a] - m.loc[a, [x for x in o if x != a]].mean() for a in o]), reference=0.0))
    pd.DataFrame(rows).to_csv(OUT / "tests.csv", index=False)
    T.log("tests done")
    E = explained(S, X, w, lam, factors, rng)
    E.to_csv(OUT / "explained.csv", index=False)
    pd.set_option("display.width", 220, "display.max_rows", 200)
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    print(R.sort_values("z2", ascending=False).head(25).round(3).to_string(index=False))
    print(E[E.part.isin(["common", "own"])].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
