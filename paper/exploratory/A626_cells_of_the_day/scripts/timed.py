"""A626, with a recorded hour: nuclei of failing hearts operated on in the morning (6 to 10 am) or in the afternoon (2 to 6 pm), made by `timed_hearts.py`.

    H = Hearts(B)                          one Cell per cell type: genes it makes (share >= .5 in the heart), difference the bulk predicts between 8 and 16 h
    c.T(d)                                 evidence: sum over genes of w p delta; delta: morning minus afternoon, patients weighted by V (`link.Reading`)
    c.full                                 T on average if the genes keep the whole difference seen between sudden deaths at these hours

d: +.5 morning, -.5 afternoon. `power` draws d at random; the real hours are read by `hours()`, called only by the scoring.
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import link as K  # noqa: E402
import sequence as G  # noqa: E402
import reference as R  # noqa: E402
import contexts as X  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common.paths import DATA  # noqa: E402

DIR, MORNING, AFTERNOON = DATA / "heart_timed_jia2024", 8.0, 16.0
META = ["donor", "cell", "n_cells", "depth"]


def hours():
    """donor -> (sleep apnoea, morning), from the group letters of the record: A apnoea morning, B apnoea afternoon, C none morning, D none afternoon."""
    t = pd.read_csv(DIR / "donors.csv").set_index("donor")
    g = t.title.map(lambda s: re.search(r"Group ([A-D])", s)[1])
    return pd.DataFrame(dict(apnoea=g.isin(["A", "B"]), morning=g.isin(["A", "C"])))


class Cell:
    def __init__(self, q, B, cell, kind="hour", organ="heart", low=K.MAIN, high=1.01):
        self.cell, self.donor, self.depth = cell, q.donor.to_numpy(), q.depth.to_numpy(float)
        self.E = C.Expression.from_counts(q.drop(columns=META).reset_index(drop=True), self.depth, min_cpm=5)
        genes = self.E.y.columns
        ref, share = B.slopes(organ, kind), B.share(organ)
        p, r = share[cell].reindex(genes), ref.reindex(genes)
        r = R.shrink(r[["re", "im"]].fillna(0).to_numpy().T, r["var"].fillna(np.inf).to_numpy())
        self.e = B.at_hour(organ, MORNING) - B.at_hour(organ, AFTERNOON)               # difference of the clock state between the two times
        use = ~genes.isin(C.EXCLUDED) & genes.isin(ref.index)
        self.j = np.flatnonzero((p >= low).to_numpy() & (p < high).to_numpy() & use)
        self.genes, self.p = genes[self.j], (self.e @ r)[self.j]
        still = np.flatnonzero((np.sum(r**2, 0) == 0) & ~genes.isin(C.EXCLUDED))
        self.Y, self.still = self.E.y.to_numpy(float), still
        self.halves = []
        for g, rf, bf, tie, part in B.halves(organ, kind):
            at = g.get_indexer(self.genes)
            self.halves.append((self.e @ rf[:, at], self.e @ bf[:, at], np.einsum("a,acg,c->g", self.e, tie[..., at], self.e), part))

    def set(self, labels):
        """`labels`: strata of the patients (sleep apnoea or not); they and the depth are taken out."""
        lab = pd.factorize(np.asarray(labels))[0]
        X = np.c_[np.eye(lab.max() + 1)[lab], np.log(self.depth) - np.log(self.depth).mean()]
        self.B0 = L.basis(X)
        y = self.Y - self.B0 @ (self.B0.T @ self.Y)
        n = len(y) - self.B0.shape[1]
        var = np.maximum((y**2).sum(0) / n, 1e-9)
        z = y[:, self.still] / np.sqrt(var[self.still])
        self.V = np.linalg.inv(np.eye(len(y)) + K.RHO * z @ z.T / len(self.still))
        self.y, self.w = y[:, self.j], 1 / np.maximum(var[self.j], np.quantile(var[self.j], .05))
        s = np.sqrt(self.w)
        X = L.basis(G.design(self.genes, self.E.y.mean().to_numpy()[self.j]) * s[:, None])
        own, parts = lambda x: x - X @ (X.T @ (x * s)) / s, sum(h[3] for h in self.halves)    # noqa: E731  see link.Reading
        self.Q, self.Qc = (self.V @ (self.y @ (self.w * x)) for x in (self.p, own(self.p)))     # Qc: freed of level, length and GC content of the genes
        self.full, self.fullc = (sum(np.sum(self.w * (f(a) * b - t)) for a, b, t, _ in self.halves) / parts for f in (lambda x: x, own))
        return self

    def clean(self, d):
        return d - self.B0 @ (self.B0.T @ d)

    def T(self, d, Q=None):
        d = self.clean(d)
        return float(d @ (self.Q if Q is None else Q) / (d @ self.V @ d))

    def genes_table(self, d):
        """Per gene: difference found, its t, difference predicted."""
        d = self.clean(d)
        q = d @ self.V @ d
        b = d @ self.V @ self.y / q
        e = self.y - np.outer(d, b)
        s = np.sqrt(np.einsum("ig,ij,jg->g", e, self.V, e) / (len(d) - self.B0.shape[1] - 1) / q)
        return pd.DataFrame(dict(cell=self.cell, gene=self.genes, found=b, t=b / s, predicted=self.p))


def load(B, kind="hour", least=K.LEAST, min_cells=30, **k):
    t = pd.read_parquet(DIR / "pseudobulk.parquet")
    t = t[t.n_cells >= min_cells]
    n = t.donor.nunique()
    out = []
    for c, q in t.groupby("cell"):
        if len(q) == n and c in B.share("heart"):
            v = Cell(q.sort_values("donor"), B, c, kind, **k)
            if len(v.j) >= least:
                out.append(v)
    return out


def clock_slopes(B, organ="heart"):
    """Clock genes of the organ against the recorded hour, sudden deaths: 2 x 14 (mean over its tissues), and their variance."""
    num, den, names = 0.0, 0.0, list(C.CLOCK.genes)
    for t, o in zip(B.P.t, B.organ):
        if o == organ:
            c = L.Context(L.Tissue(t.name, t.organ, t.person, t.Y, [(t.states[1][0], None)], t.design, X.AXES), None, C.EXCLUDED)
            b, _, v = c.slopes()
            at, S = c.genes.get_indexer(names), np.linalg.inv(c.h[0].T @ c.h[0])
            assert (at >= 0).all()
            num, den = num + b[:, at] / v[at], den + 1 / v[at]
    return pd.DataFrame(num / den, columns=names)


def clock_reading(c, b):
    """The same evidence for the clock genes of a cell type (`c.set` first): T(d), and T if they differ as much as between sudden deaths at these hours."""
    g = [x for x in b.columns if x in c.E.y.columns and c.E.counts[x] >= 3]
    y = c.E.y[g].to_numpy(float)
    y = y - c.B0 @ (c.B0.T @ y)
    u = lambda h: np.array([np.cos(h * C.W24), np.sin(h * C.W24)])                     # noqa: E731
    p = (u(MORNING) - u(AFTERNOON)) @ b[g].to_numpy()
    v = np.maximum((y**2).sum(0) / (len(y) - c.B0.shape[1]), 1e-9)
    w = 1 / np.maximum(v, np.quantile(v, .25))
    Q = c.V @ (y @ (w * p))
    return lambda d: float(c.clean(d) @ Q / (c.clean(d) @ c.V @ c.clean(d))), float(np.sum(w * p * p)), g, p


def draw(rng, labels):
    """Morning / afternoon at random, balanced within strata."""
    d = np.empty(len(labels))
    for s in np.unique(labels):
        j = np.flatnonzero(np.asarray(labels) == s)
        d[j] = rng.permutation(np.r_[np.full(len(j) // 2, .5), np.full(len(j) - len(j) // 2, -.5)])
    return d


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    B = R.Bulk()
    b = clock_slopes(B)
    print("clock genes, predicted morning minus afternoon:", ((np.array([np.cos(MORNING * C.W24), np.sin(MORNING * C.W24)]) - np.array([np.cos(AFTERNOON * C.W24), np.sin(AFTERNOON * C.W24)])) @ b).round(2).to_dict())
    H, rng, rows = load(B, "body"), np.random.default_rng(6260), []
    for r in range(200):
        lab = rng.permutation(np.repeat([0, 1], 8))
        q = [clock_reading(c.set(lab), b) for c in H]
        for _ in range(10):
            d = draw(rng, lab)
            rows.append([x[0](d) for x in q] + [x[1] for x in q])
    x = np.array(rows)
    T, F = x[:, :len(H)], x[:, len(H):].mean(0)
    print(pd.DataFrame(dict(cell=[c.cell for c in H], clock_genes=[len(v[2]) for v in q], expected=F / T.std(0))).round(2).to_string())
    a = F / T.var(0)
    print("all cells together:", round(float((a * F).sum() / (T @ a).std()), 2), flush=True)
    for kind in ("hour", "body"):
        H = load(B, kind)
        rng, rows = np.random.default_rng(626), []
        for r in range(200):                                                           # strata at random too: the letters are not read
            lab = rng.permutation(np.repeat([0, 1], 8))
            for c in H:
                c.set(lab)
            for _ in range(10):
                d = draw(rng, lab)
                rows.append([c.T(d) for c in H] + [c.full for c in H])
        x = np.array(rows)
        T, F = x[:, :len(H)], x[:, len(H):]
        sd, full = T.std(0), F.mean(0)
        t = pd.DataFrame(dict(cell=[c.cell for c in H], genes=[len(c.j) for c in H], daily=[int((c.p != 0).sum()) for c in H], full=full, expected=full / sd))
        a = np.maximum(full, 0) / sd**2
        both = (T @ a).std()
        t.loc[len(t)] = ["all cells", t.genes.sum(), t.daily.sum(), np.nan, float((a * full).sum() / both)]
        print(kind, "\n", t.round(2).to_string(), flush=True)
        t.assign(kind=kind).to_csv(HERE.parents[1] / f"output/power_timed_{kind}.csv", index=False)
