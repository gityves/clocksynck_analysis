"""A632, part 2, power end to end. Donors' clock states exchanged as wholes in GTEx and in every atlas, so no real link is read; one planted day of every gene, made of a
gene's, a cell type's and an organ's part (0.1, 0.2, 0.7 as in A624), goes into the whole tissues as far as the cells make the gene, and into the cells of the atlases, each
part kept by a set amount. Then everything is read again: GTEx slopes, predictions, what they are worth, the atlases.

    python cellpower632.py [--jobs 4] [--runs 30]         # ../output/{cell_power_runs,cell_power,cell_units}.csv"""
import argparse
import multiprocessing as mp
import time
import warnings

import cells632 as K
import numpy as np
import pandas as pd

import bulk632 as M
from clocksync.config import limit_threads
from common import gene_link as L

SPLIT, SHARE, DRAWS = (.1, .2, .7), .15, 300
CASES = {"all": (.6, .6, .6), "organ not": (.6, .6, 0.0), "cell type not": (.6, 0.0, .6), "gene only": (.6, 0.0, 0.0), "half": (.3, .3, .3)}
Z = {}


def load(name, k, B, sets=0):
    A = K.Atlas(name, B, k, sets=sets, still=Z["still"])
    return A if A.u else None


def true(A, s, rng):
    """A state for every donor, given the state as read: read = true + its error."""
    h, every, noise = s
    ok = np.isfinite(every)
    v = np.nan_to_num(L.two(every))
    raw = np.cov(v[ok].T)
    e, w = np.linalg.eigh(raw - np.eye(2) * noise[ok].mean())
    S = (w * np.maximum(e, .05 * np.trace(raw))) @ w.T
    B = S @ np.linalg.inv(S + np.eye(2) * noise[ok].mean())
    e, w = np.linalg.eigh(S - B @ S)
    return v @ B.T + rng.standard_normal(v.shape) @ (w * np.sqrt(np.maximum(e, 0))).T


def run(job):
    seed, case = job
    limit_threads(1)
    B, rng, n = Z["B"], np.random.default_rng([6322, seed, list(CASES).index(case)]), len(Z["B"].genes)
    G, C, R = SPLIT
    kinds = sorted({k for t in B.A.common.values() for k in t})
    u, hit = M.Q.waves(rng, n), rng.random(n) < SHARE
    by_cell = {k: M.Q.waves(rng, n) for k in kinds}
    organ = {(o, k): M.Q.waves(rng, n) for o in B.organs + [None] for k in kinds}
    ex, extra = M.Q.W.exchange(B.P.t, rng), []
    size = [Z["amp"][i] * M.Q.per_state(ex[i][0]) for i in range(len(B.P.names))]
    unit = {o: float(np.mean([a for a, q in zip(size, B.organ) if q == o])) for o in B.organs}       # one size per organ: its tissues are read together
    for i, t in enumerate(B.P.names):
        s, at = B.A.common[t].reindex(B.P.genes[i]).fillna(0), B.P.pos[i]
        b = np.sqrt(G) * u[:, at]
        for k in s:
            b = b + s[k].to_numpy() * (np.sqrt(C) * by_cell[k][:, at] + np.sqrt(R) * organ[B.organ[i], k][:, at])
        extra.append((ex[i][0], b * hit[at] * unit[B.organ[i]]))
    B.P.set([x[1] for x in ex], extra)
    B.ahead = dict.fromkeys(B.organs, 0.0)
    B.read()
    mean = float(np.mean(list(unit.values())))
    blocks, kept = [], CASES[case]
    every = [(A, K.units(A, B)) for A in Z["atlases"]]
    K.worth([u for _, U in every for u in U])
    for A, U in every:
        if not U:
            continue
        s = A.states()
        order = A.order(rng)
        H = true(A, s, rng)
        t = []
        for x in U:
            o = A.organ if x.has_own else None
            beta = (kept[0] * np.sqrt(G) * u + kept[1] * np.sqrt(C) * by_cell[x.k] + kept[2] * np.sqrt(R) * organ[o, x.k]) * hit * (unit[o] if o else mean)
            t.append(x.T(*s, order=order, true=H, X=x.plant(beta)))
        blocks.append((U, np.concatenate(t), K.draws(A, U, DRAWS, rng)))
    B.P.set()
    out = []
    for model, parts in (("three", ("gene", "cell type", "organ")), ("two", ("shared", "organ"))):
        p = K.Pool(blocks, model)
        est, se, null = p.fit(), p.error(), p.null()
        pv = (1 + (null >= est).sum(0)) / (1 + len(null))
        t = kept if model == "three" else ((G * kept[0] + C * .75 * kept[1]) / (G + C * .75), kept[2])
        out += [dict(seed=seed, case=case, model=model, part=k, truth=t[j], est=est[j], se=se[j], sd_exchanged=null[:, j].std(), p=pv[j], atlases=len(blocks), units=sum(len(b[0]) for b in blocks)) for j, k in enumerate(parts)]
    return out


def setup(sets=0):
    B = K.Bulk()
    daily = np.any([np.sum(B.full[o][0] ** 2, 0) > K.LIMIT / 2 * B.full[o][1] for o in B.organs], 0)
    nowhere = set(pd.read_csv(K.I.MADE).gene)
    Z.update(B=B, still=[g for g, h in zip(B.genes, daily) if not h and g not in nowhere], amp=np.array(M.Q.amplitude(B.P)))
    Z["atlases"] = [a for a in (load(n, k, B, sets) for k, n in enumerate([*K.S.ATLASES, *K.MORE])) if a is not None]
    return Z


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--runs", type=int, default=30)
    ap.add_argument("--cases", nargs="*", default=list(CASES))
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    setup()
    print(f"{len(Z['atlases'])} atlases, {time.time() - t0:.0f} s", flush=True)
    jobs, rows = [(s, c) for s in range(a.runs) for c in a.cases], []
    if a.jobs == 1:
        for j in jobs:
            t1 = time.time()
            r = run(j)
            print(f"{time.time() - t1:.0f} s", pd.DataFrame(r).round(3).to_string(), flush=True)
        raise SystemExit
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows += r
            if n % 5 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
                pd.DataFrame(rows).to_csv(M.OUT / "cell_power_runs.csv", index=False)
    r = pd.DataFrame(rows)
    r.to_csv(M.OUT / "cell_power_runs.csv", index=False)
    r = r.assign(covered=(r.est - r.truth).abs() < 1.96 * r.se, called=(r.p <= .025) & (r.est - 1.96 * r.se > 0))
    t = r.groupby(["case", "model", "part"], sort=False).agg(runs=("seed", "size"), truth=("truth", "first"), est=("est", "mean"), sd=("est", "std"), se=("se", "mean"), covered=("covered", "mean"), called=("called", "mean"), p05=("p", lambda x: (x <= .05).mean()), units=("units", "mean")).round(3)
    t.to_csv(M.OUT / "cell_power.csv")
    print(t.to_string(), f"\n{time.time() - t0:.0f} s")
