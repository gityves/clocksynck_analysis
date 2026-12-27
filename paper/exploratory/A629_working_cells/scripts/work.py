"""A629: do the daily genes of an organ's working cells swing more where the organ's clock is stronger, and more so than those of its supporting cells?

Same data, estimator and test as A628 (`loud.py`); only the genes differ: a gene counts for the working cells of an organ if they make >= 0.6 of its mRNA together,
and it is compared between organs whose working cells make it (hepatocytes in the liver, keratinocytes in the skin, muscle fibres in muscle and so on).

    python work.py power [--jobs 6] [--runs 40]      # ../output/{power_runs,power,design}.csv
    python work.py score [blind <folder>]            # ../output/{slopes,sizes}.csv
"""
import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A628_louder_organs/scripts")]
import loud as Q  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import power628 as P  # noqa: E402
import score628 as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, N, WORK, PER = HERE.parents[1] / "output", 9999, "working cells", 200            # PER: genes drawn per organ
EVERYWHERE = {"stratified epithelium", "gland", "muscle fibre", "cardiomyocyte", "hepatocyte", "cholangiocyte", "thyrocyte", "alveolar type 1", "alveolar type 2", "airway epithelium", "luminal epithelium", "basal epithelium",
              "epithelium", "gland epithelium", "ovarian stroma", "tubule epithelium", "podocyte", "acinar cell", "duct cell", "endocrine cell", "urothelium"}
HERE_ONLY = {"smooth muscle": {"artery", "gut wall", "uterus"}, "adipocyte": {"fat", "breast"}, "Schwann cell": {"nerve"}, "T / NK cell": {"spleen", "lymph node"}, "B / plasma cell": {"spleen", "lymph node"}}
CASES = [(w, s, scatter) for scatter in P.SCATTER for w, s in ((0.0, 0.0), (.5, 0.0), (1.0, 0.0), (1.0, 1.0))]      # s of working cells, of supporting cells
Z = {}


def working(M, G, atlas):
    """`loud.Made` for the working cells, on the tissues of M (.clock: part of every tissue's clock mRNA that they make)."""
    genes = {t: next(g.genes[g.names.index(t)] for g in G.values() if t in g.names) for t in M.tissues}
    W, E = {}, object.__new__(Q.Made)
    E.clock = []
    for t, o in zip(M.tissues, M.organ):
        s = atlas.common[t]
        kinds = [c for c in s if c in EVERYWHERE or o in HERE_ONLY.get(c, ())]
        E.clock.append(sum(Q.clock_share(atlas, t, c) for c in kinds))
        s = s[kinds].sum(1).reindex(genes[t])
        W[t] = s[s >= Q.MADE]
    W = pd.DataFrame({t: s for t, s in W.items() if len(s) >= Q.LEAST}).reindex(columns=M.tissues)
    has = W.notna().T.groupby(np.array(M.organ)).any().T
    W, has, rng, keep = W[(k := has.sum(1) >= 2)].sort_index(), has[k].sort_index(), np.random.default_rng(629), set()
    for o in has:                                                                      # thousands of genes: PER of every organ are enough
        g = has.index[has[o]]
        keep |= set(g if len(g) <= PER else rng.choice(g, PER, replace=False))
    E.tissues, E.organ, E.organs, E.cells, E.share = M.tissues, M.organ, M.organs, [WORK], {WORK: W[W.index.isin(keep)]}
    return E


def add_amounts(T, E):
    """Animals: amount of the working cells (mean of the genes that only they make), taken out as that of every other kind of cell."""
    for i, t in enumerate(T.names):
        own = T.atlas.own[t].reindex(T.genes[i])
        k = own.isin([c for c in own.dropna().unique() if c in EVERYWHERE or T.organ[i] in HERE_ONLY.get(c, ())]).to_numpy()
        if k.sum() >= 8:
            z, arm = T.y[i][:, k], T._arms(i)
            z = z - arm @ np.linalg.lstsq(arm, z, rcond=None)[0]
            T.amount[i][WORK] = (z / z.std(0)).mean(1)


def load(data):
    G, M = P.load(data)
    E = working(M, G, G["sudden"].P.atlas if data == "gtex" else G[data].atlas)
    if data != "gtex":
        add_amounts(G[data], E)
    return G, M, E


def fits(G, M, E, perm):
    """({(reading, what): Slope}, strengths, curves)."""
    x, sq = Q.strengths(M, G), lambda g, i, k: g.squares(i, None, k)                    # noqa: E731
    w, C = Q.sizes(E, G, WORK, sq), {c: Q.sizes(M, G, c, sq) for c in M.cells}
    hows, out = [h for h in ("between", "change") if h in x], {}
    B = {"working cells": {h: (x[h], [getattr(w, h)], Q.TAU[h]) for h in hows}, "supporting cells": {h: (x[h], [getattr(v, h) for v in C.values()], Q.TAU[h]) for h in hows},
         "working minus supporting": {h: (x[h], [Q.contrast(getattr(w, h), getattr(v, h)) for v in C.values()], Q.TAU[h] * np.sqrt(2)) for h in hows}}
    for what, b in B.items():
        for h in hows:
            out[h, what] = Q.Slope([b[h]], perm)
        if len(hows) == 2:
            out["both", what] = Q.Slope(list(b.values()), perm)
    return out, x, w, C


def rest(G, E, x, w, perm):
    """Companion: the same genes in the same organs, read for what differs between donors or animals at a given clock state or hour."""
    r = Q.sizes(E, G, WORK, lambda g, i, k: (g.rest(i),) if isinstance(g, Q.Group) else (g.rest(i, None, k),), how=Q.level)
    out, hows = {}, [h for h in ("between", "change") if h in x]
    for what, curve, tau in (("rest of the variance", lambda h: getattr(r, h), 1), ("working cells minus rest of the variance", lambda h: Q.contrast(getattr(w, h), getattr(r, h)), np.sqrt(2))):
        b = {h: (x[h], [curve(h)], Q.TAU[h] * tau) for h in hows}
        out |= {(h, what): Q.Slope([b[h]], perm) for h in hows}
        if len(hows) == 2:
            out["both", what] = Q.Slope(list(b.values()), perm)
    return out


def pooled(F):
    one = {k: {w: f["both" if k == "gtex" else "between", w] for h, w in f if h == "between"} for k, f in F.items()}
    return {name: {("both", w): sum((one[k][w] for k in sets[1:]), one[sets[0]][w]) for w in one[sets[0]]} for name, sets in (("animals", P.SETS[1:]), ("all three", P.SETS)) if set(sets) <= set(F)}


# ---- power -----------------------------------------------------------------------------------------------------------------------------------


def run(job):
    seed, (sw, ss, scatter) = job
    limit_threads(1)
    F = {}
    for k, z in Z.items():
        rng = np.random.default_rng([629, seed, int(100 * sw), int(100 * ss), list(P.SCATTER).index(scatter), P.SETS.index(k)])
        a, b = P.slopes(z | dict(M=z["E"], size=z["size_work"]), sw, scatter, rng), P.slopes(z, ss, scatter, rng)
        b = {g: [u + v for u, v in zip(a[g], b[g])] for g in a}
        for n, g in z["G"].items():
            if isinstance(g, Q.Group):
                g.set([(e[0], e[1]) for e in P.W.exchange(g.P.t, rng)], b[n], z["tissue"][n])
            else:
                g.plant(z["still"], b[n], z["tissue"][n], rng)
        F[k] = fits(z["G"], z["M"], z["E"], Q.exchanges(len(z["M"].organs), P.N_PERM, rng))[0]
        for g in z["G"].values():
            g.set() if isinstance(g, Q.Group) else g.reset()
    return [dict(seed=seed, s_work=sw, s_support=ss, scatter=scatter, data=k, reading=h, what=w, **dict(zip(("est", "lo", "hi", "p"), t.read())), organs=t.organs) for k, f in (F | pooled(F)).items() for (h, w), t in f.items()]


def power(jobs, runs):
    t0, design = time.time(), []
    for data in P.SETS:
        P.setup(data)                                                                  # what A628 plants, with the supporting cells
        z = P.Z[data]
        z["E"] = working(z["M"], z["G"], z["G"]["sudden"].P.atlas if data == "gtex" else z["G"][data].atlas)
        if data != "gtex":
            add_amounts(z["G"][data], z["E"])
        v = [Q.Made.table(z["E"], g, WORK, lambda i, c: g.squares(i, None, c)) for k, g in z["G"].items() if k != "icu"]      # noqa: B023  over all organs together
        z["size_work"] = {WORK: float(np.nanmean(v[0][0] - 2 * v[0][1]))}
        W = z["E"].share[WORK]
        design += [dict(data=data, organ=o, genes=int(W.loc[:, [t for t, q in zip(z["E"].tissues, z["E"].organ) if q == o]].notna().any(axis=1).sum())) for o in z["E"].organs]
        Z[data] = z
        print(f"{time.time() - t0:.0f} s {data}: {len(W)} genes; mean squared rhythm over all organs {z['size_work']}", flush=True)
    d = pd.DataFrame(design)
    d.to_csv(OUT / "design.csv", index=False)
    print(d.to_string(), flush=True)
    todo, rows = [(k, c) for k in range(runs) for c in CASES], []
    with mp.get_context("fork").Pool(jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, todo)):
            rows += r
            if n % 20 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(todo)}", flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "power_runs.csv", index=False)
    true = np.select([r.what == "working cells", r.what == "supporting cells"], [r.s_work, r.s_support], r.s_work - r.s_support)
    r = r.assign(true=true, found=r.lo > 0, covered=(r.lo <= true + 1e-9) & (r.hi >= true - 1e-9), below_half=r.hi < .5, width=(r.hi - r.lo) / 2)
    r = r.groupby(["data", "reading", "what", "scatter", "s_work", "s_support"]).agg(runs=("seed", "size"), est=("est", "median"), sd=("est", "std"), found=("found", "mean"), covered=("covered", "mean"), below_half=("below_half", "mean"), half_width=("width", "median")).round(3)
    r.to_csv(OUT / "power.csv")
    print(r[r.index.get_level_values("reading") == "both"].to_string())


# ---- score -----------------------------------------------------------------------------------------------------------------------------------


def score():
    rows, size, F = [], [], {}
    for j, data in enumerate(P.SETS):
        G, M, E = load(data)
        perm = Q.exchanges(len(M.organs), N, S.rng(629, j))
        F[data], x, w, C = fits(G, M, E, perm)
        F[data] |= rest(G, E, x, w, perm)
        for how in ("between", "change") if data == "gtex" else ("between",):
            for name, v in ({WORK: w} | C).items():
                v = getattr(v, how)
                size += [dict(data=data, reading=how, cell=name, organ=M.organs[o], log_strength=x[how][o], log_size=Q.U[np.argmax(v[o])], lo=(near := Q.U[v[o] > v[o].max() - .5]).min(), hi=near.max()) for o in np.flatnonzero(np.isfinite(v).all(1))]
        k = np.isfinite(w.between).all(1) & np.isfinite(x["between"])                  # s if every kind of cell went its own way, clock and outputs together (as in A628)
        own, share, leak = S.spread(w.between[k]), float(np.mean(M.by_organ(M.tissues, E.clock)[k])), 1 - float(np.nanmean(E.share[WORK]))
        rows.append(dict(data=data, reading="every kind of cell its own way", what=WORK, est=share * own**2 / np.var(x["between"][k], ddof=1) + leak, organs=int(k.sum()), spread=own, share=share, leak=leak))
        if data == "gtex":                                                             # each organ left out
            for o, name in enumerate(M.organs):
                y = {h: np.where(np.arange(len(M.organs)) == o, np.nan, x[h]) for h in ("between", "change")}
                t = Q.Slope([(y[h], [getattr(w, h)], Q.TAU[h]) for h in y], Q.exchanges(len(M.organs), N, S.rng(629, 9)))
                rows.append(S.row(t, data=data, reading=f"both, without {name}", what=WORK))
    rows = [S.row(t, data=k, reading=h, what=w) for k, f in (F | pooled(F)).items() for (h, w), t in f.items()] + rows
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "slopes.csv", index=False)
    pd.DataFrame(size).to_csv(OUT / "sizes.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["power", "score"])
    ap.add_argument("blind", nargs="*")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    if a.blind:                                                                        # trial of the code: strengths handed to other organs
        S.blind()
        OUT, N = S.OUT, S.N
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    power(a.jobs, a.runs) if a.part == "power" else score()
    print(f"{time.time() - t0:.0f} s")
