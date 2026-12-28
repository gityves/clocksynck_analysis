"""A631, power before scoring, end to end. The rhythm that goes with the real clock state is taken out of every gene (clock genes too); one new state per person is drawn, the
clock genes get it with the strengths read, the daily genes with sizes (strength) ** s times a scatter between cell types; then everything is read again from the expression:
states, their common unit, strengths, sizes, slope. What the genes of a cell type really do is used once, as one mean over all cell types of an atlas (how large rhythms are).

    python power631.py [--jobs 6] [--runs 40]        # ../output/{readable,power_runs,power,cell_types}.csv

scatter: SD of the log size around the line; own: part of its variance that belongs to the family of cell (the same in all atlases); leak: part of every cell type's RNA that
comes from the others (mean of the atlas)."""
import argparse
import multiprocessing as mp
import time
import warnings

import inside as I
import numpy as np
import pandas as pd

from clocksync.config import limit_threads
from common import gene_link as L

SHARE, DRAWS = .3, 999                                                                 # part of the daily genes of the bulk that are daily in a cell type
CASES = [(s, tau, own, 0.0) for tau in (.35, .6) for own in (0, 1) for s in (0.0, .5, 1.0)] + [(0.0, .35, .5, leak) for leak in (.1, .25)]
READ = ("excess", "daily", "other")
Z, GOOD, ERROR = {}, [], {}
READABLE = .5                                                                          # an atlas counts if the sizes read share at least this much of their variance with the sizes planted


def load(k):
    A = I.Atlas(I.ATLASES[k], k)
    R = A.read()
    A.strength = np.log(np.maximum(np.abs(R["z"]), 1e-3))
    c = np.flatnonzero(A.clear)
    A.strength = A.strength - A.strength[c].mean() + R["strength"].mean()
    A.strength[c] = R["strength"]
    A.size = max(np.mean([np.nanmean(R["B2"]["daily"][:, j] - 2 * R["V"]["daily"][:, j]) for j in range(len(c))]), 1e-6)       # one number per atlas
    x = A.states()
    z, v = A.factor(x)
    every, noise = A.scores(x, z, v)[1:]
    A.H, A.known = np.nan_to_num(L.two(every)), np.isfinite(every)
    e, W = np.linalg.eigh(np.cov(A.H[A.known].T))
    d = np.maximum(e - noise[A.known].mean(), .05 * e.sum())
    A.shrink = (W * np.sqrt(d / e)) @ W.T
    for u in A.u:                                                                      # the real rhythm out
        y, h = u["y"].to_numpy(float), A.H[u["at"]] * A.known[u["at"]][:, None]
        h = h - u["B"] @ (u["B"].T @ h)
        u["rest"] = -h @ np.linalg.solve(h.T @ h, h.T @ y)
    A.wave = pd.DataFrame(I.C.CLOCK.X - I.C.CLOCK.X.mean(0), index=list(I.C.CLOCK.genes))
    return A


def plant(A, x, s, tau, own, leak, common, rng):
    wave = lambda k: np.exp(rng.normal(-.36, .6, k)) * np.stack([np.cos(p := rng.uniform(0, 2 * np.pi, k)), np.sin(p)])      # noqa: E731  mean square 1
    c, n = np.flatnonzero(A.clear), len(A.daily)
    fam = np.array([common[I.F.family(A.name, A.u[i]["cell"])] for i in c])
    a = np.exp(s * (x[c] - x[c].mean()) + tau * (np.sqrt(own) * fam + np.sqrt(1 - own) * rng.standard_normal(len(c))))
    a *= np.sqrt(A.size / SHARE / np.mean(a**2))
    gene, hit = wave(n), rng.random(n) < SHARE
    B = []
    for i in range(len(A.u)):
        b = pd.DataFrame(0.0, index=A.u[i]["y"].columns, columns=[0, 1])
        k = A.wave.index.intersection(b.index)
        b.loc[k] = np.exp(x[i]) * A.wave.loc[k].to_numpy()
        if A.clear[i]:
            d = pd.DataFrame((a[list(c).index(i)] * np.sqrt(.5) * (gene * hit + wave(n) * (rng.random(n) < SHARE))).T, index=A.daily)
            d = d[d.index.isin(b.index)]
            b.loc[d.index] = d.to_numpy()
        B.append(b)
    if leak:
        e = pd.DataFrame({i: np.exp(A.u[i]["level"]) for i in c})
        mean = e.fillna(0).mean(1)
        soup = sum(B[i].mul(e[i], axis=0).reindex(e.index).fillna(0) for i in c).div(e.fillna(0).sum(1), axis=0)
        for i in c:
            part = (leak * mean / e[i]).clip(upper=.9).reindex(B[i].index).fillna(0)
            B[i] = B[i].mul(1 - part, axis=0) + soup.reindex(B[i].index).fillna(0).mul(part, axis=0)
    who = rng.choice(np.flatnonzero(A.known), len(A.donors), replace=len(A.donors) > A.known.sum())
    H = A.H[who] @ A.shrink
    delta = [pd.DataFrame(u["rest"] + (h := H[u["at"]] - u["B"] @ (u["B"].T @ H[u["at"]])) @ b.to_numpy().T, columns=u["y"].columns) for u, b in zip(A.u, B)]
    return lambda i, w: delta[i][list(getattr(w, "genes", w))].to_numpy()


def check(job):
    """One atlas, planted sizes around s = 0.5: how far strengths are read off, and whether sizes read go with sizes planted."""
    n, seed = job
    limit_threads(1)
    A, key = Z[n], [6311, I.ATLASES.index(n), seed]
    common = {I.F.family(n, u["cell"]): 0.0 for u in A.u}
    p = plant(A, A.strength, .5, .35, 0, 0.0, common, np.random.default_rng(key))
    x = A.strength[A.clear]
    size = .5 * (x - x.mean()) + .35 * np.random.default_rng(key).standard_normal(len(x))      # the first numbers `plant` draws
    R = A.read(plant=p)
    u = I.Q.U[np.argmax(I.size(R, "excess"), 1)]
    off = R["strength"] - x
    return [dict(atlas=n, cell=c, seed=seed, off=o, size=a, read=b) for c, o, a, b in zip(A.cells(), off - off.mean(), size - size.mean(), u - u.mean())]


def run(job):
    seed, case = job
    limit_threads(1)
    s, tau, own, leak = case
    rng = np.random.default_rng([631, seed, CASES.index(case)])
    names = {A.name: A.cells() for A in Z.values()}
    common = {f: rng.standard_normal() for f in sorted({I.F.family(n, u["cell"]) for n, A in Z.items() for u in A.u})}
    perm, blocks, off = I.families(names, GOOD, DRAWS, rng), {g: {} for g in READ}, []
    for n, A in Z.items():
        if n not in GOOD:
            continue
        R = A.read(plant=plant(A, A.strength, s, tau, own, leak, common, rng))
        x = I.Q.calibrated(R["strength"], ERROR[n])
        for g in READ:
            blocks[g][n] = (x, I.size(R, g))
        off.append(np.polyfit(A.strength[A.clear], R["strength"], 1)[0])
    out = []
    for what, b in blocks.items():
        out.append(dict(seed=seed, s=s, scatter=tau, own=own, leak=leak, genes=what, strength_slope=np.mean(off), **dict(zip(("est", "lo", "hi", "p"), I.slope(b, perm).read()))))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--quick", action="store_true", help="scatter 0.35, no family part, s 0 and 1, and the leaks")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0, rows = time.time(), []
    for k, n in enumerate(I.ATLASES):
        Z[n] = load(k)
    pd.DataFrame([dict(atlas=n, cell=u["cell"], family=I.F.family(n, u["cell"]), donors=len(u["donor"]), clock=np.exp(x)) for n, A in Z.items() for u, x, c in zip(A.u, A.strength, A.clear) if c]).to_csv(I.OUT / "cell_types.csv", index=False)
    print({n: round(A.size, 5) for n, A in Z.items()}, f"{time.time() - t0:.0f} s", flush=True)
    with mp.get_context("fork").Pool(a.jobs) as pool:
        t = pd.DataFrame([r for o in pool.imap_unordered(check, [(n, k) for n in Z for k in range(40)]) for r in o])
    e = t.groupby(["atlas", "cell"], sort=False).off.apply(lambda o: np.sqrt(np.mean(o**2))).rename("error").reset_index()
    e["follows"] = e.atlas.map(t.groupby("atlas").apply(lambda q: np.sum(q["size"] * q.read) ** 2 / np.sum(q["size"] ** 2) / np.sum(q.read**2)))
    e["size"], e["used"] = e.atlas.map({n: A.size for n, A in Z.items()}), e.follows >= READABLE
    e.to_csv(I.OUT / "readable.csv", index=False)
    GOOD += list(e.atlas[e.used].unique())
    ERROR.update({n: e.set_index(["atlas", "cell"]).error.loc[n].reindex(Z[n].cells()).to_numpy() for n in GOOD})
    print(e.groupby("atlas", sort=False).agg(cells=("cell", "size"), error=("error", "median"), follows=("follows", "first"), size=("size", "first"), used=("used", "first")).round(4).to_string(), f"\n{time.time() - t0:.0f} s", flush=True)
    jobs = [(k, c) for k in range(a.runs) for c in CASES if not a.quick or c[3] or (c[1] == .35 and not c[2] and c[0] != .5)]
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows += r
            if n % 40 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(I.OUT / "power_runs.csv", index=False)
    r = r.assign(found=r.lo > 0, below_half=r.hi < .5, below_full=r.hi < 1, covered=(r.lo <= r.s + 1e-9) & (r.hi >= r.s - 1e-9), half_width=(r.hi - r.lo) / 2)
    r = r.groupby(["genes", "leak", "own", "scatter", "s"]).agg(runs=("s", "size"), strength_slope=("strength_slope", "median"), est=("est", "median"), half_width=("half_width", "median"), found=("found", "mean"),
                                                               below_half=("below_half", "mean"), below_full=("below_full", "mean"), covered=("covered", "mean")).round(2)
    r.to_csv(I.OUT / "power.csv")
    pd.set_option("display.width", 200)
    print(r.to_string(), f"\n{time.time() - t0:.0f} s")
