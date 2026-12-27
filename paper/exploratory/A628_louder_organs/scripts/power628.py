"""A628, power before scoring. Real expression without any real link: in GTEx the clock states are exchanged between donors as wholes, in the animals the 24 h waves
are taken out and the hours exchanged. Planted: 15 % of the genes of every kind of supporting cell are daily, as strong on average over ALL organs as in the data (in
intensive care at 0.6 of sudden deaths, A627), and their amplitude goes with the strength of the organ's clock to the power s. Organs and kinds of cell scatter
around it: `fixed` (the same in both states) and `state` (new in each), SD of the log amplitude, half of the variance common to all cells of an organ. The organs'
own clocks are planted into their own samples and read again, so errors that a sample's clock genes share with its other genes are in.

    python power628.py [--jobs 6] [--runs 40] [--data gtex baboon mouse]      # ../output/{power_runs,power}.csv, design_<data>.csv
"""
import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import loud as Q  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import power612 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, SHARE, N_PERM = HERE.parents[1] / "output", .15, 1999
UNITS = HERE.parents[2] / "A624_makers/output/units.csv"
LOST = dict(sudden=1.0, icu=.6)
SCATTER = {"little": (.2, .1), "middle": (.3, .2), "much": (.4, .3)}                   # fixed, state
CASES = [(s, scatter) for scatter in SCATTER for s in (0.0, .5, 1.0)]
SETS = ["gtex", "baboon", "mouse"]
Z = {}                                                                                 # data set -> what is planted there


def load(data):
    """(groups, genes made by each kind of cell)."""
    import maps628 as MP
    if data == "gtex":
        m, A = Q.X.meta(), MP.atlas()
        G = {g: Q.Group(g, A, m) for g in Q.STATES}
    else:
        import animals as AN
        T = AN.Timed(data)
        G, A = {data: T}, T.atlas
    return G, Q.Made(G, A)


def overall(G, M):
    """Mean squared rhythm of each kind of cell's genes over ALL organs; no organ is told apart. GTEx: A624's table."""
    if "sudden" in G:
        u = pd.read_csv(UNITS)
        u = u[u.reading == "body, amounts out"].assign(k=lambda d: d.cell.map(lambda c: Q.D.ONE_NAME.get(c, c)))
        return {k: float(np.average(q["all"], weights=q.genes)) for k, q in u[u.k.isin(Q.CELLS)].groupby("k")}
    g, = G.values()
    return {c: float(np.nanmean(v[0] - 2 * v[1])) for c in M.cells for v in [M.table(g, c, lambda i, k: g.squares(i, None, k))]}


def slopes(z, s, scatter, rng):
    """{group: [2 x genes per tissue]}. A daily gene keeps half of its pattern between organs (A624: 0.25 to 0.6)."""
    G, M, (fixed, state) = z["G"], z["M"], SCATTER[scatter]
    x, n = z["x"], len(M.organs)
    noise = lambda sd, common: sd * np.sqrt(.5) * (common + rng.standard_normal(n))     # noqa: E731
    wave = lambda k: np.exp(rng.normal(-.36, .6, k)) * np.stack([np.cos(h := rng.uniform(0, 2 * np.pi, k)), np.sin(h)])      # noqa: E731  mean square 1
    organ_fixed, organ_state = rng.standard_normal(n), rng.standard_normal((len(G), n))
    out = {g: [np.zeros((2, len(p))) for p in G[g].genes] for g in G}
    for c, share in M.share.items():
        k = len(share)
        gene, hit = wave(k), rng.random(k) < SHARE
        here = {o: (wave(k), rng.random(k) < SHARE) for o in M.organs}
        f = noise(fixed, organ_fixed)
        for j, g in enumerate(G):
            v = np.where(np.isfinite(x[j]), x[j] - np.nanmean(x[j]), 0)
            a = np.exp(s * v + f + noise(state, organ_state[j]))
            a *= LOST.get(g, 1) * np.sqrt(max(z["size"][c], 0) / SHARE / np.mean(a**2))
            for i, t in enumerate(G[g].names):
                o = M.organ[M.tissues.index(t)]
                p = share[t].to_numpy()
                at = G[g].genes[i].get_indexer(share.index)
                ok = np.isfinite(p) & (at >= 0)
                b = a[M.organs.index(o)] * np.sqrt(.5) * (gene * hit + here[o][0] * here[o][1])
                out[g][i][:, at[ok]] += b[:, ok] * p[ok]
    return out


def fits(G, M, perm):
    """({(reading, cells): Slope}, strengths, sizes per kind of cell)."""
    x, S = Q.strengths(M, G), {c: Q.sizes(M, G, c, lambda g, i, k: g.squares(i, None, k)) for c in M.cells}
    out = {}
    for name, cells in [(c, [c]) for c in M.cells] + [("all", M.cells), ("no smooth muscle", [c for c in M.cells if c != "smooth muscle"])]:
        B = {"between": (x["between"], [S[c].between for c in cells], Q.TAU["between"])}
        if "change" in x:
            B["change"] = (x["change"], [S[c].change for c in cells], Q.TAU["change"])
        for how, blocks in [(h, [b]) for h, b in B.items()] + ([("both", list(B.values()))] if len(B) == 2 else []):
            out[how, name] = Q.Slope(blocks, perm)
    return out, x, S


def pooled(F):
    """One s for several data sets: the animals, and all three."""
    main = {k: {c: f["both" if k == "gtex" else "between", c] for h, c in f if h == "between"} for k, f in F.items()}
    out = {}
    for name, sets in (("animals", SETS[1:]), ("all three", SETS)):
        if set(sets) <= set(F):
            out[name] = {("both", c): sum((main[k][c] for k in sets[1:]), main[sets[0]][c]) for c in main[sets[0]]}
    return out


def planted(z, s, scatter, rng):
    b = slopes(z, s, scatter, rng)
    for k, g in z["G"].items():
        if isinstance(g, Q.Group):
            g.set([(e[0], e[1]) for e in W.exchange(g.P.t, rng)], b[k], z["tissue"][k])
        else:
            g.plant(z["still"], b[k], z["tissue"][k], rng)
    F = fits(z["G"], z["M"], Q.exchanges(len(z["M"].organs), N_PERM, rng))[0]
    for g in z["G"].values():
        g.set() if isinstance(g, Q.Group) else g.reset()
    return F


def run(job):
    seed, (s, scatter) = job
    limit_threads(1)
    F = {k: planted(z, s, scatter, np.random.default_rng([628, seed, int(100 * s), list(SCATTER).index(scatter), SETS.index(k)])) for k, z in Z.items()}
    return [dict(seed=seed, s=s, scatter=scatter, data=k, reading=h, cell=c, **dict(zip(("est", "lo", "hi", "p"), t.read())), organs=t.organs) for k, f in (F | pooled(F)).items() for (h, c), t in f.items()]


def setup(data):
    G, M = load(data)
    x = Q.strengths(M, G)
    tissue = {k: g.strength()[0] for k, g in G.items()}
    shrink = lambda v, r: np.nanmean(v) + np.sqrt(r) * (v - np.nanmean(v))              # noqa: E731  strengths as they are without the error of reading them
    rel = {k: max(1 - np.nanmean(x["error"][j] ** 2) / np.nanvar(x["raw"][j], ddof=1), .3) for j, k in enumerate(G)}
    z = dict(G=G, M=M, size=overall(G, M), tissue={k: shrink(tissue[k], rel[k]) for k in G}, still=G[data].still() if data != "gtex" else None)
    z["x"] = np.stack([M.by_organ(g.names, z["tissue"][k]) for k, g in G.items()])
    Z[data] = z
    d = pd.DataFrame(dict(organ=M.organs, **{f"strength_{k}": x["raw"][j] for j, k in enumerate(G)}, **{f"error_{k}": x["error"][j] for j, k in enumerate(G)},
                          **{c: [int(w.loc[:, [t for t, o in zip(M.tissues, M.organ) if o == q]].notna().any(axis=1).sum()) for q in M.organs] for c, w in M.share.items()})).round(3)
    d.to_csv(OUT / f"design_{data}.csv", index=False)
    print(f"{data}\n{d.to_string(index=False)}\nreliability of the strengths {rel}; mean squared rhythm over all organs {z['size']}\nSD over organs:", {k: round(float(np.nanstd(x[k], ddof=1)), 3) for k in ("between", "change") if k in x}, flush=True)


def table(r):
    r = r.assign(found=r.lo > 0, covered=(r.lo <= r.s + 1e-9) & (r.hi >= r.s - 1e-9), below_half=r.hi < .5, width=(r.hi - r.lo) / 2)
    return r.groupby(["data", "reading", "cell", "scatter", "s"]).agg(runs=("seed", "size"), organs=("organs", "median"), est=("est", "median"), sd=("est", "std"), found=("found", "mean"), covered=("covered", "mean"),
                                                              below_half=("below_half", "mean"), half_width=("width", "median")).round(3)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", nargs="+", default=SETS, choices=SETS)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--first", type=int, default=0)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    for data in a.data:
        setup(data)
    jobs, rows = [(k, c) for k in range(a.first, a.first + a.runs) for c in CASES], []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows += r
            if n % 20 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
                pd.DataFrame(rows).to_csv(OUT / "power_runs.csv", index=False)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "power_runs.csv", index=False)
    table(r).to_csv(OUT / "power.csv")
    print(table(r).to_string())
