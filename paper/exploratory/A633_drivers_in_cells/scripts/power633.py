"""A633, power. Donors' states exchanged as wholes, so no real link is read. Planted: a background day of the genes that binding does not explain (15 % of the genes; 0.1 shared
by all, 0.2 by a cell type, 0.7 by cell type and organ, as in whole tissue), and a cue: 300 of the 1,000 genes that a factor binds most, all at one hour.

    python power633.py [--jobs 6] [--runs 40]        # ../output/{power_runs,power}.csv
"""
import argparse
import multiprocessing as mp
import time
import warnings

import drivers633 as D  # sets the paths
import cellpower632 as Q
import numpy as np
import pandas as pd

import bulk632 as M
from clocksync.config import limit_threads

Z, SHARE, PERMS = {}, .15, 99
EVERY, FIBRO, BREAST = "everywhere", "cell type: fibroblast", "organ: breast"
CASES = [("none", None, 0)] + [(p, f, s) for s in (1.0, 2.0) for p, fs in ((EVERY, ("NR3C1", "HSF1", "HIF1A", "SREBF1", "ARNTL", "list cortisol", "list heat")), (FIBRO, ("NR3C1", "HSF1", "SREBF1", "list cortisol")), (BREAST, ("SREBF1", "list heat"))) for f in fs]


def targets(S, f, rng):
    k = np.zeros(len(S.genes), bool)
    if f.startswith("list "):
        k[S.genes.isin(S.lists[f[5:]])] = True
    else:
        b = np.where(S.n_units >= 10, S.B[:, S.factors.index(f)], -1)
        k[rng.choice(np.argsort(-b)[:1000], 300, replace=False)] = True
    return k


def run(job):
    seed, c = job
    limit_threads(1)
    S, (pattern, f, size) = Z["S"], CASES[c]
    rng = np.random.default_rng([633, seed, c])
    n, order, amp = len(S.genes), S.orders(rng), Z["amp"]
    H = {A.name: Q.true(A, S0, rng) for A in S.atlases for S0 in [Z["states"][A.name]]}
    waves = lambda: M.Q.waves(rng, n)                                                  # noqa: E731
    hit, u = rng.random(n) < SHARE, waves()
    cell, both = {k: waves() for k in sorted(set(S.family))}, {}
    cue = np.zeros((2, n))
    if f:
        t = rng.uniform(0, 2 * np.pi)
        cue = np.outer([np.cos(t), np.sin(t)], targets(S, f, rng)) * size
    a, G = S.slopes(Z["states"], order, genes=True)
    for i, x in enumerate(S.u):
        w = both.setdefault((x.organ, x.family), waves())
        beta = (np.sqrt(.1) * u + np.sqrt(.2) * cell[x.family] + np.sqrt(.7) * w) * hit
        if pattern in ("everywhere", "cell type: " + x.family, "organ: " + x.organ):
            beta = beta + cue
        beta = D.K.off(beta * amp, x.u["load"])
        inv, h, q, ok = S.ops(x, Z["states"][x.atlas], order[x.atlas])
        r = np.where(ok[:, None], H[x.atlas][x.u["at"]], 0)
        r = r - q @ (q.T @ r)
        b = inv @ (h.T @ x.u["V"] @ r) @ beta[:, x.J]
        G[i][:, x.J] += b
        a[i] += b @ x.W[x.J]
    N = S.by_genes(G, rng, PERMS)
    E, out = Z["E"], []
    for p in E.M:
        s, donors, genes = E.stat(a, p), Z["null"][p], E.stat(N, p)
        size_, sd_ = np.abs(E.rows(a, p).mean(0)), Z["sd"][p]
        pg, pd_ = (1 + (genes >= s).sum(0)) / (1 + PERMS), (1 + (donors >= s).sum(0)) / (1 + len(donors))
        m = np.abs(E.rows(N, p).mean(1))                                               # size of the mean alone, against exchanged genes and exchanged donors
        pm = np.maximum((1 + (m >= size_).sum(0)) / (1 + PERMS), (1 + (sd_ >= size_).sum(0)) / (1 + len(sd_)))
        zg = size_**2 / np.maximum((m**2).mean(0) + (sd_**2).mean(0), 1e-12)           # both kinds of noise added: mean of squares, 1 without a link
        out.append(pd.DataFrame(dict(seed=seed, case=c, planted=pattern, factor=f, pattern=p, reading=S.names, p_scatter=np.maximum(pg, pd_), p_size=pm, z=zg, p_both=np.exp(-zg))))
    return pd.concat(out)


def setup():
    S = D.Setup()
    rng = np.random.default_rng(6330)
    states = S.states()
    null = np.stack([S.slopes(states, S.orders(rng)) for _ in range(Z.get("draws", 400))])
    E = D.Patterns(S, np.sqrt(null.var(0).mean(1)))
    Z.update(S=S, states=states, E=E, null={p: E.stat(null, p) for p in E.M}, sd={p: np.abs(E.rows(null, p).mean(1)) for p in E.M})
    return Z


def amplitude():
    """Daily size of a rhythmic gene per unit of the clock state, as planted in A632 (mean over GTEx organs)."""
    m, A = M.X.meta(), None
    T = M.X.organs(m, "sudden", least=50, hours=True)
    P = type("P", (), dict(t=T, organ=[t.organ for t in T]))
    ex = M.Q.W.exchange(T, np.random.default_rng(1))
    return float(np.mean([a * M.Q.per_state(e[0]) for a, e in zip(M.Q.amplitude(P), ex)]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--one", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    setup()
    Z["amp"] = amplitude()
    S, E = Z["S"], Z["E"]
    print(f"{time.time() - t0:.0f} s: {len(S.atlases)} atlases, {len(S.u)} cell types, {len(E.organs)} organs; size of a planted rhythm {Z['amp']:.3f};", {p: len(w) for p, w in E.where.items()}, flush=True)
    jobs, rows = [(s, c) for s in range(a.runs) for c in range(len(CASES))], []
    if a.one:
        t1 = time.time()
        r = run((0, 1))
        print(f"{time.time() - t1:.0f} s a run\n", r[r.pattern == r.planted].sort_values("p_both").head(12).round(3).to_string(index=False))
        raise SystemExit
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows.append(r)
            if n % 40 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
                pd.concat(rows).to_parquet(D.DATA / "tmp/a633_power_runs.parquet")
    r = pd.concat(rows)
    r.to_parquet(D.DATA / "tmp/a633_power_runs.parquet")
    print("done", len(r), flush=True)
