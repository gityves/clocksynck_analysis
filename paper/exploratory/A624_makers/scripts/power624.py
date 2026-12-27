"""A624, power before scoring. Real expression of sudden deaths; clock states exchanged between donors as wholes, so no real link is read. Planted: 15 % of
the genes with half the daily amplitude of the rhythmic genes of A100 (daily genes are 10 to 14 % of all genes in the best measured tissues).

    python power624.py [--jobs 6] [--runs 40]      # ../output/{power_runs,power}.csv, gate.json

1. Mixture (H624.1): whole skin = its layers mixed by the map, against layers mixed evenly (the map says nothing).
2. Supporting cells (H624.2): a programme in the genes of each cell type, against none.
3. Gene, cell type, organ (H624.3): slopes made of a part of the gene, of the cell type that makes it and of the organ; cell-type part 0.3 or 0.
"""
import argparse
import json
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import power612 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, SHARE, N_NULL = HERE.parents[1] / "output", .15, 199
SKIN = ["Skin - Sun Exposed (Lower leg)", "Skin - Not Sun Exposed (Suprapubic)"]
Z = {}


def waves(rng, shape):
    a, h = np.exp(rng.normal(0, .35, shape)), rng.uniform(0, 2 * np.pi, shape)
    return a * np.stack([np.cos(h), np.sin(h)])


def amplitude(P):
    amp, other = W.amplitudes()
    return [amp.get(o, other) for o in P.organ]


def per_state(true):
    """Daily amplitude -> slope per unit of the state."""
    return 1 / np.sqrt(np.trace(np.cov(true.T)))


# ---- 1 -----------------------------------------------------------------------------------------------------------------------------------


def skin_genes(P, A, Lay, i):
    p = D.skin_share(A, P.names[i], P.genes[i])
    g = P.genes[i][p.notna().to_numpy() & P.genes[i].isin(Lay.genes)]
    return g, p[g].to_numpy(float), P.genes[i].get_indexer(g), Lay.genes.get_indexer(g)


def mix(P, A, Lay, n_labels=0, rng=None):
    """right - swapped over both skins of GTEx, its error from donors and volunteers left out in turn, p of shares exchanged between genes of one level."""
    I = [P.names.index(t) for t in SKIN]
    G = [skin_genes(P, A, Lay, i) for i in I]

    def stat(cells=None, without=(), p=None):
        e, d, ve, vd = Lay.slopes(without)
        x = []
        for n, (i, (g, share, a, b)) in enumerate(zip(I, G)):
            s = P.beta(i, None if cells is None else P.cells(without=cells))
            v = s[3] * np.trace(np.linalg.inv(s[2]))
            x.append(D.mixture(s[0][:, a], v[a], share if p is None else p[n], e[:, b], d[:, b], ve[b], vd[b]))
        x = np.mean(x, 0)
        return np.array([x[0] - x[1], x[0], x[1]])

    full = stat()
    jd = np.array([stat(cells=k)[0] for k in range(P.n_groups)])
    jv = np.array([stat(without=(q,))[0] for q in Lay.people])
    se = np.sqrt(sum((len(j) - 1) / len(j) * np.sum((j - j.mean()) ** 2) for j in (jd, jv)))
    out = dict(difference=full[0], right=full[1], swapped=full[2], se=float(se))
    if n_labels:
        null = []
        bins = [pd.qcut(A.maps["skin"].level.reindex(g).max(1).rank(method="first"), 20, labels=False).to_numpy() for g, *_ in G]
        for _ in range(n_labels):
            order = [np.lexsort((rng.random(len(b)), b)) for b in bins]
            to = [np.lexsort((rng.random(len(b)), b)) for b in bins]
            p = [np.empty(len(b)) for b in bins]
            for q, o, u, (_, share, _, _) in zip(p, order, to, G):
                q[o] = share[u]
            null.append(stat(p=p)[0])
        out["p_labels"] = float((1 + np.sum(np.array(null) >= full[0])) / (n_labels + 1))
    return out


def run_mix(seed, case):
    P, A, Lay = Z["P"], Z["A"], Z["Lay"]
    rng = np.random.default_rng([6241, seed, case == "map"])
    ex = W.exchange(P.t, rng)
    e, d, ve, vd = Lay.slopes()
    amp, extra = Z["amp"], []
    for i, t in enumerate(P.t):
        b = np.zeros((2, len(P.genes[i])))
        if P.names[i] in SKIN:
            g, p, a, j = skin_genes(P, A, Lay, i)
            sh = lambda x, v: x * np.clip(1 - v / np.maximum(np.sum(x**2, 0), 1e-12), 0, 1)                                                    # noqa: E731
            q = p if case == "map" else np.full(len(p), .5)
            m = q * sh(e[:, j], ve[j]) + (1 - q) * sh(d[:, j], vd[j])
            b[:, a] = m * amp[i] * per_state(ex[i][0]) / np.sqrt(np.quantile(np.sum(m**2, 0), 1 - SHARE / 2))
        extra.append((ex[i][0], b))
    P.set([x[1] for x in ex], extra)
    r = mix(P, A, Lay, 99, rng)
    P.set()
    return dict(part="mixture", case=case, seed=seed, est=r["difference"] / max(r["right"] + r["swapped"], 1e-9), se=r["se"], called=bool(r["difference"] - 1.645 * r["se"] > 0 and r["p_labels"] < .05), p=r["p_labels"], by_persons=bool(r["difference"] - 1.645 * r["se"] > 0))


# ---- 2 -----------------------------------------------------------------------------------------------------------------------------------


def null_link(P, U, rng, n, stats=("few",)):
    """Evidence of every unit with states exchanged: per statistic n x units."""
    need = {i: np.unique(np.concatenate([j for a, _, j in U if a == i])) for i in {u[0] for u in U}}
    out = {s: np.empty((n, len(U))) for s in stats}
    for r in range(n):
        ex = W.exchange(P.t, rng)
        chi = {}
        for i, j in need.items():
            h, y = P.c[i].project(ex[i][1]), P.y[i][:, j]
            c, hh = h.T @ y, h.T @ h
            fit = np.einsum("ag,ab,bg->g", c, np.linalg.inv(hh), c)
            chi[i] = pd.Series(fit / ((y**2).sum(0) - fit) * max(P.c[i].q.sum() - 2, 1), index=j)
        for s in stats:
            out[s][r] = [D.STAT[s](chi[i][j].to_numpy()) for i, _, j in U]
    return out


def support(P, U, rng, n, stat="few", null=None):
    obs, null = D.link(P, U, stat), null_link(P, U, rng, n, (stat,))[stat] if null is None else null[stat]
    m, s = null.mean(0), null.std(0)
    z, zn = (obs - m) / s, (null - m) / s
    a, b = D.pooled(z, U, P), np.array([D.pooled(q, U, P) for q in zn])
    return z, (1 + (null >= obs).sum(0)) / (n + 1), a, (1 + (b >= a.to_numpy()).sum(0)) / (n + 1)


def run_support(seed, case):
    P, A, U = Z["P"], Z["A"], Z["U"]
    rng = np.random.default_rng([6242, seed, int(100 * case)])
    ex = W.exchange(P.t, rng)
    extra = []
    for i in range(len(P.t)):
        b = np.zeros((2, len(P.genes[i])))
        for a, _, j in U:
            if a == i and case:
                k = rng.choice(j, max(int(round(case * len(j))), 1), replace=False)
                b[:, k] = waves(rng, len(k)) * Z["amp"][i] * per_state(ex[i][0])
        extra.append((ex[i][0], b))
    P.set([x[1] for x in ex], extra)
    null, out = null_link(P, U, rng, N_NULL, tuple(D.STAT)), []
    for stat in D.STAT:
        z, p, a, pa = support(P, U, rng, N_NULL, stat, null)
        holm = holm_(pa)
        out += [dict(part=f"support, {stat}", case=case, seed=seed, cell=c, est=a[c], p=pa[n], called=bool(holm[n] < .05)) for n, c in enumerate(D.SUPPORT)]
        out += [dict(part=f"unit, {stat}", case=case, seed=seed, cell=f"{P.names[i]}|{k}", est=z[n], p=p[n], called=bool(p[n] < .05), genes=len(j)) for n, (i, k, j) in enumerate(U)]
    P.set()
    return out


def holm_(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.maximum.accumulate((len(p) - np.arange(len(p))) * p[o])
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


# ---- 3 -----------------------------------------------------------------------------------------------------------------------------------


def error(full, j):
    """Standard error per part: persons left out in groups (jackknife) and genes (sandwich), added."""
    n = len(j)
    return {k: float(np.sqrt((n - 1) / n * np.sum((j[k] - j[k].mean()) ** 2) + full[k + "_se_genes"] ** 2)) for k in ("C", "G", "R")}


def parts(P, Kp):
    full = D.components(Kp.table())
    return full, error(full, pd.DataFrame([D.components(Kp.table(without=g)) for g in range(P.n_groups)]))


def plant(P, A, amp, G, C, rng, share=SHARE):
    """States and slopes of a programme with a part of the gene (G), of the cell type that makes it (C), and of cell type and organ (1 - G - C)."""
    ex, n, R = W.exchange(P.t, rng), len(P.all), 1 - G - C
    hit, u, by_cell, organ, extra = rng.random(n) < share, waves(rng, n), {}, {}, []
    for i, t in enumerate(P.names):
        s, at = A.common[t].reindex(P.genes[i]).fillna(0), P.pos[i]
        b = np.sqrt(G) * u[:, at]
        for k in s:
            by_cell.setdefault(k, waves(rng, n))
            organ.setdefault((P.organ[i], k), waves(rng, n))
            b = b + s[k].to_numpy() * (np.sqrt(C) * by_cell[k][:, at] + np.sqrt(R) * organ[P.organ[i], k][:, at])
        extra.append((ex[i][0], b * hit[at] * amp[i] * per_state(ex[i][0])))
    P.set([x[1] for x in ex], extra)


def run_parts(seed, case):
    """Gene part 0.3, cell-type part `case`, organ part the rest (variances), mixed by the makers of every tissue."""
    P, Kp = Z["P"], Z["Kp"]
    plant(P, Z["A"], Z["amp"], .3, case, np.random.default_rng([6249, seed, int(100 * case)]))
    full, se = parts(P, Kp)
    P.set()
    true = dict(C=case, G=.3, R=.7 - case)
    return [dict(part="parts", case=case, cell=k, seed=seed, est=full[k], se=se[k], se_genes=full[k + "_se_genes"], truth=true[k], covered=bool(abs(full[k] - true[k]) < 1.96 * se[k]), called=bool(full[k] - 1.645 * se[k] > 0), rows=full["rows"]) for k in true]


JOBS = {"mix": run_mix, "support": run_support, "parts": run_parts}


def go(job):
    limit_threads(1)
    r = JOBS[job[0]](*job[1:])
    return r if isinstance(r, list) else [r]


def setup(amounts=False):
    m = X.meta()
    A = D.Atlas()
    T = [t for t in X.organs(m, "sudden", least=50, hours=True) if t.info["tissue"] in A.share]
    P = D.Panel(T, A, amounts=amounts)
    Z.update(P=P, A=A, U=D.units(P), Kp=D.Kept(P), Lay=D.Layers(), amp=amplitude(P))
    return Z


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--parts", nargs="*", default=["mix", "support", "parts"])
    ap.add_argument("--amounts", action="store_true", help="amount of every cell type (mean of its own genes) taken out of genes and states")
    a = ap.parse_args()
    RUNS = OUT / ("power_runs_amounts.csv" if a.amounts else "power_runs.csv")
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    setup(a.amounts)
    print(f"{time.time() - t0:.0f} s: {len(Z['P'].names)} tissues, {len(set(Z['P'].organ))} organs, {len(Z['U'])} units, {len(Z['Kp'].pairs)} ordered pairs, {len(Z['Lay'].people)} volunteers", flush=True)
    cases = {"mix": ["map", "even"], "support": [0.0, .1, .15, .3], "parts": [0.0, .15, .3]}
    jobs = [(k, s, c) for k in a.parts for s in range(a.runs) for c in cases[k]]
    rows = []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(go, jobs)):
            rows += r
            if n % 20 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
                pd.DataFrame(rows).to_csv(RUNS, index=False)
    r = pd.DataFrame(rows)
    r = r.reindex(columns=list(dict.fromkeys([*r.columns, "cell", "truth", "se", "covered"])))
    r.to_csv(RUNS, index=False)
    print(r[r.part.str.startswith("unit")].groupby(["part", "case"]).called.mean().round(3).to_string())
    print(r[~r.part.str.startswith("unit")].groupby(["part", "case", "cell"], dropna=False).agg(runs=("seed", "size"), est=("est", "mean"), truth=("truth", "mean"), sd=("est", "std"), se=("se", "mean"), called=("called", "mean"), covered=("covered", "mean")).round(3).to_string())
