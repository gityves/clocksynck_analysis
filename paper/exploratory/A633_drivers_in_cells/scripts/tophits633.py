"""A633, sharper reading: a factor's top binding targets among the genes a cell type expresses, in place of the average binding of all genes. Planted runs only; donors' states are
exchanged as wholes, no real link is read.

    python tophits633.py [--jobs 6] [--runs 20] [--one]        # needs tmp/a633_setup.pkl (Setup, 400 exchanges); ../output/{tophits_power,tophits_false}.csv

Readings per cell type: mean slope of the set against all other expressed genes, weighted by precision.
    raw   200 genes with the highest score
    own   200 genes with the highest score beyond what the gene has for factors in general (score regressed on the mean over factors)
    list  known targets of a cue; a cell type with fewer than 5 of them takes no part (in `drivers633` it made the whole pattern empty, counted as a call)
Planted truth. broad: 300 of the 1,000 highest scores, as in `power633.py`; sharp: 100 of the first 200 and 200 of the next 800. Both by raw score, which favours `raw`.
"""
import argparse
import multiprocessing as mp
import pickle
import time
import warnings

import power633 as W  # sets the paths
import drivers633 as D
import numpy as np
import pandas as pd

import cellpower632 as Q
import bulk632 as M
from clocksync.config import limit_threads

Z, TOP, PERMS = {}, 200, 99
FIVE, FIBRO = ("NR3C1", "HSF1", "HIF1A", "SREBF1", "ARNTL"), W.FIBRO
CASES = [(None, None, 0, "")] + [(p, f, s, k) for s in (1.0, 2.0) for p, fs, k in (
    (W.EVERY, FIVE, "broad"), (W.EVERY, FIVE, "sharp"), (FIBRO, ("NR3C1", "HSF1"), "sharp"), (W.EVERY, ("list cortisol", "list heat"), "list")) for f in fs]


def own(B):
    """Score of a factor beyond the gene's mean over factors."""
    X = (B - B.mean(0)) / np.maximum(B.std(0), 1e-9)
    g = X.mean(1)
    return X - np.outer(g, g @ X / (g @ g))


def sets(S):
    """Replace the weights of every cell type by those of the sets; `x.has`: readings with at least 5 genes."""
    S.names = [f"{k} {f}" for k in ("raw", "own") for f in S.factors] + ["list " + k for k in S.lists]
    score = (S.B, own(S.B))
    member = np.stack([S.genes.isin(g) for g in S.lists.values()], 1)
    for x in S.u:
        v = x.u["v"][x.J]
        w = 1 / np.maximum(v, np.quantile(v, .2))
        cols = []
        for s in score:
            k = np.zeros((len(x.J), s.shape[1]))
            np.put_along_axis(k, np.argpartition(-s[x.J], TOP, axis=0)[:TOP], 1, 0)
            cols.append(k)
        k = np.c_[cols[0], cols[1], member[x.J]] * w[:, None]
        x.has = (k > 0).sum(0) >= 5
        A = k / np.maximum(k.sum(0), 1e-12) - (w / w.sum())[:, None]
        A = np.where(x.has, A / np.sqrt(np.sum(A**2 / w[:, None], 0)), 0).astype(np.float32)
        x.W = np.zeros((len(S.genes), A.shape[1]), np.float32)
        x.W[x.J] = A
        x.P = (x.u["VY"][:, x.J] @ A).astype(float)


class Patterns(D.Patterns):
    """As in `drivers633`, with each reading averaged over the cell types that have it."""

    def __init__(self, S, sd):
        super().__init__(S, np.where(np.stack([x.has for x in S.u]), sd, np.nan))
        has = np.stack([x.has for x in S.u]).astype(float)
        self.K = {}
        for p, m in self.M.items():
            up, down = np.maximum(m, 0), np.maximum(-m, 0)
            a, b = up @ has, down @ has
            ok = (a > 0) & ((b > 0) | (down.sum(1) == 0)[:, None])
            k = np.einsum("ru,uf->ruf", up, has) / np.where(a > 0, a, 1)[:, None] - np.einsum("ru,uf->ruf", down, has) / np.where(b > 0, b, 1)[:, None]
            self.K[p] = np.where(ok[:, None], k, 0).astype(np.float32), ok

    def rows(self, a, p):
        k, ok = self.K[p]
        z = np.einsum("ruf,...uf->...rf", k, a[..., 0, :] + 1j * a[..., 1, :], optimize=True)
        return np.where(ok, z, np.nan)

    def size(self, a, p):
        return np.abs(np.nanmean(self.rows(a, p), -2))


def targets(S, f, kind, rng):
    k = np.zeros(len(S.genes), bool)
    if kind == "list":
        return S.genes.isin(S.lists[f[5:]])
    o = np.argsort(-np.where(S.n_units >= 10, S.B[:, S.factors.index(f)], -1))
    k[rng.choice(o[:1000], 300, replace=False) if kind == "broad" else np.r_[rng.choice(o[:200], 100, replace=False), rng.choice(o[200:1000], 200, replace=False)]] = True
    return k


def run(job):
    seed, c = job
    limit_threads(1)
    S, E, (pattern, f, size, kind) = Z["S"], Z["E"], CASES[c]
    rng = np.random.default_rng([6331, seed, c])
    n, order = len(S.genes), S.orders(rng)
    H = {A.name: Q.true(A, Z["states"][A.name], rng) for A in S.atlases}
    waves = lambda: M.Q.waves(rng, n)                                                  # noqa: E731
    hit, u, cell, both = rng.random(n) < W.SHARE, waves(), {k: waves() for k in sorted(set(S.family))}, {}
    t = rng.uniform(0, 2 * np.pi)
    cue = np.outer([np.cos(t), np.sin(t)], targets(S, f, kind, rng)) * size if f else np.zeros((2, n))
    a, G = S.slopes(Z["states"], order, genes=True)
    for i, x in enumerate(S.u):
        w = both.setdefault((x.organ, x.family), waves())
        beta = (np.sqrt(.1) * u + np.sqrt(.2) * cell[x.family] + np.sqrt(.7) * w) * hit
        if pattern in (W.EVERY, "cell type: " + x.family):
            beta = beta + cue
        beta = D.K.off(beta * Z["amp"], x.u["load"])
        inv, h, q, ok = S.ops(x, Z["states"][x.atlas], order[x.atlas])
        r = np.where(ok[:, None], H[x.atlas][x.u["at"]], 0)
        r = r - q @ (q.T @ r)
        b = inv @ (h.T @ x.u["V"] @ r) @ beta[:, x.J]
        G[i][:, x.J] += b
        a[i] += b @ x.W[x.J]
    N, out = S.by_genes(G, rng, PERMS), []
    for p in E.M:
        s, sd = E.size(a, p), Z["sd"][p]
        m = E.size(N, p)
        z = s**2 / ((m**2).mean(0) + (sd**2).mean(0))                                  # exchanged genes and exchanged donors, both kinds of noise added
        out.append(pd.DataFrame(dict(seed=seed, case=c, pattern=p, reading=S.names, z=z, p=np.exp(-z), p_donors=(1 + (sd >= s).sum(0)) / (1 + len(sd)), p_genes=(1 + (m >= s).sum(0)) / (1 + PERMS))))
    return pd.concat(out)


def tables(r):
    r["kind"] = r.reading.str.split(" ").str[0]
    n = r[r.case == 0]
    false = n.groupby(["pattern", "kind"]).agg(runs=("seed", "nunique"), empty=("p", lambda v: v.isna().mean()), **{f"p < {a}": ("p", lambda v, a=a: (v < a).mean()) for a in (.05, .01, .001)}).reset_index()
    rows = []
    for c, g in r[r.case > 0].groupby("case"):
        pat, f, size, kind = CASES[c]
        for k in (("list",) if kind == "list" else ("raw", "own")):
            h = g[(g.pattern == pat) & (g.kind == k)]
            name = f if kind == "list" else f"{k} {f}"
            me = h[h.reading == name].set_index("seed")
            rank = h.assign(rank=h.groupby("seed").p.rank())[h.reading == name].set_index("seed")["rank"]
            m = h.reading.nunique()
            rows.append(dict(planted=pat, truth=kind, factor=f, size=size, reading=k, runs=len(me), median_z=me.z.median(), nominal=(me.p < .05).mean(), family=(me.p < .05 / m).mean(), median_rank=rank.median(), of=m, first=(rank == 1).mean(), top5=(rank <= 5).mean(), found=((me.p < .05 / m) & (rank.reindex(me.index) <= 5)).mean()))
    return false, pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=20)
    ap.add_argument("--one", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    with open(D.DATA / "tmp/a633_setup.pkl", "rb") as h:
        d = pickle.load(h)                                                             # written by this project (cache of Setup)
    S, states = d["S"], d["states"]
    sets(S)
    rng = np.random.default_rng(6330)
    null = np.stack([S.slopes(states, S.orders(rng)) for _ in range(400)])
    E = Patterns(S, np.sqrt(null.var(0).mean(1)))
    Z.update(S=S, states=states, amp=d["amp"], E=E, sd={p: E.size(null, p) for p in E.M})
    print(f"{time.time() - t0:.0f} s: ready, {len(S.u)} cell types, {len(S.names)} readings, {len(E.M)} patterns", flush=True)
    if a.one:
        for c in (0, 7):
            t1 = time.time()
            r = run((0, c))
            print(CASES[c], f"{time.time() - t1:.0f} s\n", r[r.pattern == W.EVERY].sort_values("p").head(8).round(4).to_string(index=False), "\nempty", r.p.isna().mean(), flush=True)
        raise SystemExit
    jobs = [(s, c) for s in range(a.runs) for c in range(len(CASES))] + [(s, 0) for s in range(a.runs, 3 * a.runs)]
    rows = []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows.append(r)
            if n % 40 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
    r = pd.concat(rows)
    r.to_parquet(D.DATA / "tmp/a633_tophits_runs.parquet")
    false, power = tables(r)
    false.round(4).to_csv(D.OUT / "tophits_false.csv", index=False)
    power.round(3).to_csv(D.OUT / "tophits_power.csv", index=False)
    print(false.round(4).to_string(index=False), "\n", power.round(2).to_string(index=False), flush=True)
