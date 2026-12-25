"""Check of `two_clocks.py` on a known truth, in the paired psoriasis series of A615: their expression, design, main axes and pairs as they are; clock states
of the two samples of a person drawn anew with the covariance the series show (between the samples too) and read with the clock's known error;
programmes planted in GTEx (as A612) and in both samples. The uninvolved skin goes with its own clock; the lesion as CASES says.

    python power_two_clocks.py [--jobs 6] [--runs 96]       # ../output/power_two_clocks{,_runs}.csv; programmes as strong as in A612 and weaker (SIZES)
"""
import argparse
import multiprocessing as mp
import warnings

import a616 as P
import numpy as np
import pandas as pd
import power612 as W
import two_clocks as B

from common import gene_link as L

D, T, C = P.D, P.T, P.C
Z, KEYS = {}, [f"{p}_{c}" for p in ("common", "own") for c in B.NAMES]
CASES = {"own part kept": (1, 0, 1, 0), "own part lost": (1, 0, 0, 0), "own part a third with the other clock": (1, 0, 0, .3)}      # true a, b of the common part, a, b of the own part


SIZES = (1, .4)                                                                       # at .4 the errors are about those of the real series


def positive(M, floor=.02):
    e, w = np.linalg.eigh(M)
    return (w * np.sqrt(np.maximum(e, floor * np.trace(M) / len(M)))) @ w.T


def states(h, c, rng):
    """True states and states as read, per sample: the two samples of a person jointly."""
    at = {(u, a): i for i, (u, a) in enumerate(zip(h.unit, h.case))}
    i, j = (np.array([at[u, a] for u in sorted(set(h.unit))]) for a in (True, False))
    x, N = np.c_[c.h[0][i], c.h[0][j]], c.noise[0]
    R = x.T @ x / np.mean([c.q[i].sum(), c.q[j].sum()])
    z = rng.standard_normal((len(i), 4)) @ positive(R - np.kron(np.eye(2), N))
    true = np.zeros(c.h[0].shape)
    true[i], true[j] = z[:, :2], z[:, 2:]
    partner = np.zeros(len(true), int)
    partner[i], partner[j] = j, i
    return true, true + rng.standard_normal(true.shape) @ positive(N, 0), partner


def run(job):
    seed, strength = job
    P.limit_threads(2)
    warnings.filterwarnings("ignore")
    rng, out = np.random.default_rng([6160, seed, int(100 * strength)]), []
    S, genes, organs = Z["sudden"], Z["genes"], Z["organs"]
    amp, other = Z["amp"]
    beta, ex = W.plant(S, organs, genes, {k: strength * v for k, v in amp.items()}, strength * other, rng), W.exchange(S, rng)
    size = W.spread(ex)
    Y = T.yardstick([W.planted(t, e[0], sum(beta[t.organ]), genes, [(e[1], t.info["raw"][1])], size) for t, e in zip(S, ex)], genes, seed)
    common, own = T.true_parts(beta, organs, "skin", Y)
    drawn = [states(h, c, rng) for h, c in zip(Z["cohorts"], Z["contexts"])]
    for case, (a, b, a_own, b_own) in CASES.items():
        cs = []
        for h, c0, (true, read, partner) in zip(Z["cohorts"], Z["contexts"], drawn):
            col = pd.Index(genes).get_indexer(h.tissue.Y.columns)
            put = lambda k, m: np.where(col >= 0, (k * common + m * own)[:, np.maximum(col, 0)], 0) / size      # noqa: E731
            y = h.tissue.Y.to_numpy(np.float32).copy()
            y[~h.case] += (true[~h.case] @ put(1, 1)).astype(np.float32)
            y[h.case] += (true[h.case] @ put(a, a_own) + true[partner[h.case]] @ put(b, b_own)).astype(np.float32)
            c = L.Context(T.with_(h.tissue, pd.DataFrame(y, columns=h.tissue.Y.columns)), genes, C.EXCLUDED)
            c.h, c.noise = [c.project(read)], c0.noise
            cs.append(c)
        out.append(dict(seed=seed, strength=strength, case=case, **B.table(Z["cohorts"], cs, Y, 400)[0]))
    D.log("run", seed, strength, "done")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=96)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    P.limit_threads(8)
    Z.update(T.load(groups=(), elsewhere=False))
    Z["amp"] = W.amplitudes()
    hs = [D.cohort(c) for c in D.contrasts(Z["organs"]) if c["design"] == "pairs" and D.disease(c["name"], c["cls"]) == "psoriasis"]
    hs = [h.clean(Z["genes"]) for h in hs if h is not None]
    cs = [D.read_clock(h, C.CLOCK, Z["offset"][h.organ]) for h in hs]
    ok = [D.readable(c, h) for h, c in zip(hs, cs)]
    Z["cohorts"], Z["contexts"] = [h for h, o in zip(hs, ok) if o], [c for c, o in zip(cs, ok) if o]
    D.log(len(Z["cohorts"]), "series,", sum(int(h.case.sum()) for h in Z["cohorts"]), "persons")
    R = []
    with mp.get_context("fork").Pool(a.jobs, maxtasksperchild=4) as pool:
        for x in pool.imap_unordered(run, [(i, v) for v in SIZES for i in range(a.runs)]):                              # saved after every run
            R += x
            pd.DataFrame(R).to_csv(P.OUT / "power_two_clocks_runs.csv", index=False)
    R, rows = pd.DataFrame(R), []
    for (strength, case), r in R.groupby(["strength", "case"], sort=False):
        truth = CASES[case]
        for k, t in zip(KEYS, truth):
            rows.append(dict(strength=strength, case=case, value=k, truth=t, mean=r[k].mean(), sd=r[k].std(), stated_se=((r[f"{k}_hi"] - r[f"{k}_lo"]) / 3.92).mean(), coverage=((r[f"{k}_lo"] <= t) & (r[f"{k}_hi"] >= t)).mean(),
                             called=(r[f"{k}_p"] < .05).mean() if f"{k}_p" in r else np.nan, runs=len(r)))
    pd.DataFrame(rows).to_csv(P.OUT / "power_two_clocks.csv", index=False)
    pd.set_option("display.width", 200)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
