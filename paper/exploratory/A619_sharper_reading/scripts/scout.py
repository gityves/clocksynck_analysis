"""A619, the scouting behind the choice of the outputs' weights, as one script. Blind: both arms pooled or labels exchanged, no case / control value.

    python scout.py --jobs 6      # ../output/scout_{weights,other_sample,donors,living}.csv

weights        biopsies of the main pool: alignment of the outputs' score with the tissue's own clock, its hour, matched gene sets in place of the clock,
               error of the log ratio of the link (outputs per unit of the clock) when labels are exchanged; persons_x: that error as a number of persons
other sample   outputs of one sample against the clock of the same person's OTHER sample (what a sample's own quality and cell mix cannot make)
donors         organs after death, donors left out: alignment with the clock of their other organs and with the recorded hour (medians over organs)
living         living tissue with known hours
`present` is the reading of A582 / A618: 115 genes, all with equal rights. Tried in passing and worse, not repeated here: the N strongest genes, a noise
pattern learned from other biopsies, weights learned on the hour itself, ridge fits within one cohort's own organ class."""
import argparse
import sys
import warnings
from multiprocessing import Pool

import a619 as Q                                                         # sets the paths
import numpy as np
import pandas as pd

M, C, O, L, OUT = Q.M, Q.C, Q.O, Q.O.L, Q.OUT
PENALTIES, AXES, FOLDS = (.01, .1, .3, 1, 3, 10), (10, 0, 20), 5
PRESENT = "present: 115 genes, equal rights"
_D: dict = {}


def hours(r):
    return np.angle(r) * 12 / np.pi


def align(v, x):
    v, x = v - v.mean(), x - x.mean()
    return np.vdot(x, v) / np.sqrt(np.vdot(x, x).real * np.vdot(v, v).real)


def solve(T, g, penalties, rows=slice(None)):
    """{penalty: weights}, one eigendecomposition for all penalties."""
    z, h = T.Z[rows][:, T.genes.get_indexer(g)], T.H[rows]
    K = (z @ z.T).astype(float)
    e, U = np.linalg.eigh(K)
    return {p: z.T @ (U @ ((U.T @ h) / (e + p * np.trace(K) / len(K))[:, None])).astype(np.float32) for p in penalties}


def cohort(i):
    c = _D["contrasts"][i]
    Q.limit_threads(2)
    warnings.filterwarnings("ignore")
    X, case, st, unit, w = M.load_contrast(c)
    labels = np.array([f"{a}|{s}" for a, s in zip(case, st)])
    clock = C.restrict(C.CLOCK, X.level.index)
    if len(clock.genes) < M.A.MIN_CLOCK:
        return [], None
    T, near = O.training(), O.training(False)
    old = C.restrict(_D["shared"], X.level.index)
    P = M.resample(case, st, unit, np.random.default_rng([Q.SEED, 70, i]), 400)[1]
    sets = C.matched_programmes(X, clock, 40, [Q.SEED, 71, i])
    g = X.y.columns[X.y.columns.isin(T.genes)]
    gn = X.y.columns[X.y.columns.isin(near.genes)]
    W = solve(T, g, PENALTIES)
    organ = np.flatnonzero(T.tissue == c["gtex"]) if c["gtex"] else []
    rows, other = [], None
    for k in AXES:
        U = M.axes_of(X, min(k, len(case) // 8), labels, clock.genes)
        x, q = M.set_terms(X, clock, labels, U)
        if q.mean() / np.mean(np.abs(x) ** 2) < .3:
            return [], None
        ps = [M.set_terms(X, s, labels, U)[0] for s in sets]

        def read(genes, weights):
            Y = C._centre(X.y[genes].to_numpy(float), labels)
            return O.score(Y - U @ (U.T @ Y), weights)

        def put(name, v):
            r = align(v, x)
            p = (v * np.conj(x) * np.exp(-1j * np.angle(r))).real
            with np.errstate(all="ignore"):
                e = np.log(np.abs((P @ p) / (P @ q) / ((~P @ p) / (~P @ q))))
            rows.append(dict(cohort=c["name"], axes_removed=k, weights=name, genes=np.nan, alignment=abs(r), hour=hours(r), matched_95=np.quantile([abs(align(v, s)) for s in ps], .95), error=M.spread(e)))

        present = M.set_terms(X, old, labels, U)[0] if len(old.genes) >= M.A.MIN_GENES else None
        if present is not None:
            put(PRESENT, present)
        new = {p: read(g, W[p]) for p in PENALTIES}
        for p in PENALTIES:
            put(f"learned, penalty {p}", new[p])
        if k == 10:
            put("learned, with genes near clock genes", read(gn, solve(near, gn, [1])[1]))
            h = g[~g.isin(_D["strongest"])]
            put("learned, without the 1,000 strongest genes", read(h, solve(T, h, [1])[1]))
            if len(organ) > 40:
                put("learned in the own organ only", read(g, solve(T, g, [1], organ)[1]))
            if unit is not None:
                a, b = np.array([(np.flatnonzero((unit == u) & case)[0], np.flatnonzero((unit == u) & ~case)[0]) for u in np.unique(unit) if ((unit == u) & case).any() and ((unit == u) & ~case).any()]).T
                rng = np.random.default_rng([Q.SEED, 72, i])
                cross = lambda v, j: abs(np.vdot(x[b[j]], v[a]) + np.vdot(x[a[j]], v[b])) / np.sqrt(np.vdot(x, x).real * np.vdot(v, v).real)      # noqa: E731
                other = dict(cohort=c["name"], pairs=len(a))
                for name, v in (("present", present), ("learned", new[1])):
                    if v is not None:
                        other |= {name: cross(v, np.arange(len(a))), f"{name}_exchanged_95": np.quantile([cross(v, rng.permutation(len(a))) for _ in range(200)], .95)}
    Q.log(c["name"], "read")
    return rows, other


def donors():
    """Donors left out in five folds. The recorded hour stays in memory; medians over organs."""
    import contexts as X
    T = O.training()
    S = [t for t in X.organs(X.meta(), axes=0, hours=True) if not t.info["tissue"].startswith("Brain")]
    g = T.genes[np.all([T.genes.isin(t.Y.columns) for t in S], 0)]
    ids = np.unique(T.person)
    fold = dict(zip(ids, np.random.default_rng([Q.SEED, 73]).permutation(len(ids)) % FOLDS))
    W = [solve(T, g, (.01, 1), np.array([fold[p] != f for p in T.person])) for f in range(FOLDS)]
    rows = []
    for t in S:
        B = L.basis(np.c_[np.ones(len(t.Y)), t.design])
        free = lambda v: v - B @ (B.T @ v)                                # noqa: E731
        cx = lambda v: v[:, 0] + 1j * v[:, 1]                             # noqa: E731
        clock, hour = (cx(free(L.two(s))) for s, _ in t.states)
        f = np.array([fold.get(p, 0) for p in np.asarray(t.person).astype(str)])
        y = free(t.Y.to_numpy(float))
        w = C.restrict(_D["shared"], t.Y.columns)
        plain = cx((lambda v: v - v.mean(1, keepdims=True))(y[:, t.Y.columns.get_indexer(w.genes)]) @ np.linalg.pinv(w.X - w.X.mean(0)).T)
        z = y[:, t.Y.columns.get_indexer(g)]
        reads = {PRESENT: plain} | {f"learned, penalty {p}": np.array([O.score(z, W[k][p])[j] for k in range(FOLDS) for j in np.flatnonzero(f == k)])[np.argsort(np.concatenate([np.flatnonzero(f == k) for k in range(FOLDS)]))] for p in (.01, 1)}
        rows += [dict(weights=n, with_other_organs_clock=abs(align(v, clock)), with_hour=abs(align(v, hour))) for n, v in reads.items()] + [dict(weights="the clock of the other organs itself", with_other_organs_clock=1, with_hour=abs(align(clock, hour)))]
    return pd.DataFrame(rows).groupby("weights", sort=False).median().reset_index()


def living():
    import contexts as X
    T, rows = O.training(), []
    for t in X.human(X.LIVING, "living"):
        B = L.basis(np.c_[np.ones(len(t.Y)), t.design] if t.design is not None else np.ones((len(t.Y), 1)))
        free = lambda v: v - B @ (B.T @ v)                                # noqa: E731
        y = free(t.Y.to_numpy(float))
        h = (lambda v: v[:, 0] + 1j * v[:, 1])(free(L.two(t.states[0][0])))
        g, W = T.weights(t.Y.columns)
        w = C.restrict(_D["shared"], t.Y.columns)
        plain = (lambda v: v[:, 0] + 1j * v[:, 1])((lambda v: v - v.mean(1, keepdims=True))(y[:, t.Y.columns.get_indexer(w.genes)]) @ np.linalg.pinv(w.X - w.X.mean(0)).T)
        a, b = align(plain, h), align(O.score(y[:, t.Y.columns.get_indexer(g)], W), h)
        rows.append(dict(series=t.name, samples=len(y), present=abs(a), present_hour=hours(a), learned=abs(b), learned_hour=hours(b)))
    return pd.DataFrame(rows)


def main(jobs):
    warnings.filterwarnings("ignore")
    pd.set_option("display.width", 220, "display.max_columns", 30)
    T = O.training()
    O.training(False)
    genes, W = T.weights(T.genes)
    _D.update(shared=C.shared_programme(), contrasts=[c for c in M.contrasts() if c["source"] == "same"], strongest=set(genes[np.argsort(-np.hypot(*W.T))[:1000]]))
    M.A._P["shared"] = _D["shared"]
    for name, f in (("donors", donors), ("living", living)):
        t = f()
        t.to_csv(OUT / f"scout_{name}.csv", index=False)
        print(t.round(2).to_string(index=False), "\n", flush=True)
    with Pool(jobs) as p:
        R = p.map(cohort, range(len(_D["contrasts"])), chunksize=1)
    A = pd.DataFrame([r for x, _ in R for r in x])
    S = pd.DataFrame([o for _, o in R if o])
    S.to_csv(OUT / "scout_other_sample.csv", index=False)
    base = A[A.weights == PRESENT].set_index(["cohort", "axes_removed"]).error
    A["ratio"] = (base.reindex(pd.MultiIndex.from_frame(A[["cohort", "axes_removed"]])).to_numpy() / A.error) ** 2
    turn = np.exp(1j * A.hour * np.pi / 12)
    G = A.assign(beats=A.alignment > A.matched_95, x=turn.to_numpy().real, y=turn.to_numpy().imag).groupby(["axes_removed", "weights"], sort=False).agg(cohorts=("cohort", "size"), alignment=("alignment", "median"), matched_95=("matched_95", "median"), beats=("beats", "mean"), error=("error", "median"), persons_x=("ratio", "median"), x=("x", "mean"), y=("y", "mean")).reset_index()
    G["hours_agree"], G["hour"] = np.hypot(G.x, G.y), np.arctan2(G.y, G.x) * 12 / np.pi
    G.drop(columns=["x", "y"]).to_csv(OUT / "scout_weights.csv", index=False)
    print(G.drop(columns=["x", "y"]).round(3).to_string(index=False), "\n")
    print("other sample of the same person:", len(S), "series; median alignment present %.2f, learned %.2f; beats 95 %% of exchanged persons in %.2f and %.2f" % (S.present.median(), S.learned.median(), (S.present > S.present_exchanged_95).mean(), (S.learned > S.learned_exchanged_95).mean()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=6)
    Q.limit_threads(4)
    sys.exit(main(ap.parse_args().jobs))
