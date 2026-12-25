"""A618, POST HOC (2026-12-25, after H618.1 passed at 1.00): could disease hide a quieter clock by adding variance to the clock genes?

(1) Along the two axes of the clock's plane apart: a weaker clock loses on both; a stress that moves some clock genes adds to one direction.
(2) Through the outputs: the part of the clock's variation that the shared outputs go with (Re E[y x*], case / control, square root).
Variance that only the clock genes gain does not enter it. Check on a known loss: slow against sudden deaths (GTEx).

    python posthoc.py --jobs 6      # ../output/posthoc_hidden_loss.csv
"""
import argparse
import warnings
from multiprocessing import Pool

import a618 as M  # sets the paths
import numpy as np
import pandas as pd

import a582 as A
from clocksync._core.plane import gene_weights
from clocksync._core.plane import projector as plane_projector
from clocksync.config import limit_threads
from common import clock_outputs as C

KEYS = ("whole plane", "well-read axis", "other axis", "with the outputs")


def axis_terms(X, w, labels, U):
    """Per sample: variance terms along the axis the clock genes read best and across it (as `C.state_covariance`, sample by sample)."""
    genes = list(w.genes)
    y = C._centre(X.y[genes].to_numpy(float), labels)
    y = y - U @ (U.T @ y)
    y = C._centre(y - y.mean(1, keepdims=True), labels)
    L = plane_projector(w, None if X.counts is None else gene_weights(X.counts[genes].to_numpy(float)[None]))
    G, W, z = len(genes), w.X - w.X.mean(0), y @ L.T
    b, eq = np.zeros((len(y), 3)), np.eye(3)
    for i, (r, s) in enumerate(((0, 0), (0, 1), (1, 1))):
        l2 = L[r] * L[s]
        c = (l2 - l2.sum() / ((1 - 1 / G) * G**2)) / (1 - 2 / G)
        b[:, i] = z[:, r] * z[:, s] - y**2 @ c
        eq[i] -= [c @ W[:, 0] ** 2, 2 * c @ (W[:, 0] * W[:, 1]), c @ W[:, 1] ** 2]
    m = np.linalg.solve(eq, b.T)                                       # M11, M12, M22 x samples
    u = np.linalg.eigh(L @ L.T)[1].T                                   # least noise first
    return [v[0] ** 2 * m[0] + 2 * v[0] * v[1] * m[1] + v[1] ** 2 * m[2] for v in u], float(np.angle(u[0][0] + 1j * u[0][1]) / C.W24 % 12)


def terms(X, case, st, unit, w, seed):
    clock, out = C.restrict(C.CLOCK, X.level.index), C.restrict(A._P["shared"], X.level.index)
    if min(len(clock.genes) - A.MIN_CLOCK, len(out.genes) - A.MIN_GENES) < 0:
        return None
    labels = np.array([f"{a}|{s}" for a, s in zip(case, st)])
    lab = pd.factorize(labels)[0]
    fix = np.bincount(lab)[lab] / (np.bincount(lab)[lab] - 1)
    U = M.axes_of(X, min(10, len(case) // 8), labels, clock.genes + out.genes)
    x, q = M.set_terms(X, clock, labels, U)
    y, _ = M.set_terms(X, out, labels, U)
    (a1, a2), hour = axis_terms(X, clock, labels, U)
    T = np.c_[q, a1, a2, (y * np.conj(x)).real] * fix[:, None]
    B = M.resample(case, st, unit, np.random.default_rng(seed))[0]
    arms = np.array([case, ~case], float) * w
    avg = lambda V, Q: V @ Q / V.sum(1, keepdims=True)                 # noqa: E731
    e = [v.sum() ** 2 / (v**2).sum() for v in arms]
    return dict(obs=avg(arms, T), boot=np.array([avg(a * B, T) for a in arms]), scale=float(avg(arms, np.abs(x)[:, None] ** 2 * fix[:, None]).mean()), h=1 / (1 / e[0] + 1 / e[1]), hour=hour)


def cohort(i):
    c = M._T[i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    r = terms(*M.load_contrast(c), [M.SEED, 80, i])
    return r and dict(r, cls=c["cls"], source=c["source"])


def organ(j):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t, r, don, genes = M._T[j]
    D, case = don.loc[r.index, ["age", "male", "ischaemic_h"]].reset_index(drop=True), don.slow.loc[r.index].to_numpy(bool)
    X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5)
    X.y = X.y.reset_index(drop=True)
    return dict(terms(X.adjusted(D), case, np.zeros(len(case), int), None, M.overlap_weights(D[["age", "male"]], case), [M.SEED, 81, j]), cls=t, source="GTEx")


def pool(R, what):
    rng, s = np.random.default_rng([M.SEED, 93]), np.array([r["obs"] * r["h"] / r["scale"] for r in R])
    b = np.array([r["boot"] * r["h"] / r["scale"] for r in R])
    G = rng.multinomial(len(R), np.ones(len(R)) / len(R), size=b.shape[2]).T[..., None]
    est = M.log_strength(s[:, 0].sum(0), s[:, 1].sum(0))
    sd = np.maximum(M.spread(M.log_strength(b[:, 0].sum(0), b[:, 1].sum(0))), M.spread(M.log_strength((b[:, 0] * G).sum(0), (b[:, 1] * G).sum(0))))
    return [dict(set=what, reading=k, cohorts=len(R), strength=np.exp(e), lower=np.exp(e - M.Z95 * d), upper=np.exp(e + M.Z95 * d), well_read_axis_h=np.median([r["hour"] for r in R])) for k, e, d in zip(KEYS, est, sd)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    jobs = ap.parse_args().jobs
    A._P["shared"] = C.shared_programme()
    M._T[:] = M.contrasts()
    with Pool(jobs) as p:
        R = [r for r in p.map(cohort, range(len(M._T)), chunksize=1) if r]
    S = [r for r in R if r["source"] == "same"]
    skin = {"skin", "psoriasis", "psoriatic arthritis (skin)", "atopic dermatitis", *M.K.SKIN_NEW}
    from common import gtex
    pb, don = gtex.load(tissues=M.ORGANS, hardy=(1, 2, 3, 4), genes="all", require_tod=False)
    don["slow"] = don.hardy.isin([3, 4])
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    M._T[:] = [(t, g.set_index("donor"), don, genes) for t, g in pb.groupby("compartment") if min(don.slow.loc[g.donor].sum(), (~don.slow.loc[g.donor]).sum()) >= 35]
    del pb
    with Pool(jobs) as p:
        Q = p.map(organ, range(len(M._T)), chunksize=1)
    T = pd.DataFrame(pool(Q, "slow against sudden deaths (known loss)") + pool(S, "main pool") + pool([r for r in S if r["cls"] not in skin], "main pool, without inflamed skin") + pool([r for r in S if r["cls"] in skin], "inflamed skin"))
    T.to_csv(M.OUT / "posthoc_hidden_loss.csv", index=False)
    pd.set_option("display.width", 200)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
