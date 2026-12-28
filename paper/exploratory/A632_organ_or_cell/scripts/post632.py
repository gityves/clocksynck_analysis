"""A632, part 2, after the result (post hoc): why does the organ's own part read below zero? One rule for all cell types says how much of an organ's day is shared; organs differ in
this, and atlases in how large their rhythms are. Everything a fit needs is stored per cell type, for the real data and for planted runs in which organs and atlases differ.

    python post632.py store [--jobs 6] [--runs 30]          # ../output/post/{real,planted}.pkl: products of the predictions (P), their worth in GTEx (M), their fit in the cells (T); no donor
"""
import argparse
import multiprocessing as mp
import pickle
import time
import warnings

import cellpower632 as Q
import cells632 as K
import numpy as np
import pandas as pd

import bulk632 as M
from clocksync.config import limit_threads

Z, POST = Q.Z, M.OUT / "post"
CASES = {"organ in full": (1.0, 1.0), "organ half": (1.0, .5), "organ not": (1.0, 0.0)}       # kept in the cells: shared part, organ's part


def keep(u, T, T0=None):
    return dict(atlas=u.A.name, organ=u.A.organ, cell=u.u["cell"], kind=u.k, has_own=u.has_own, index=u.index, P=u.P, M=u.M, w=float(u.w.mean()), here=u.here, there=u.there, genes=u.n, T=T, T0=T0)


def look(B, atlases, draws=0, rng=None, fit=None):
    out = []
    for A in atlases:
        U = K.units(A, B)
        if not U:
            continue
        s = A.states()
        T = [u.T(*s) for u in U] if fit is None else fit(A, U, s)
        T0 = K.draws(A, U, draws, rng) if draws else None
        at = np.cumsum([0] + [len(u.keys) for u in U])
        out += [keep(u, t, None if T0 is None else T0[:, i:j]) for u, t, i, j in zip(U, T, at, at[1:])]
    return out


def real(g):
    limit_threads(1)
    B = Z["B"]
    if g is not None:
        B.read(without=g)
    return look(B, Z["atlases"], 600 if g is None else 0, np.random.default_rng([6325]))


def planted(job):
    """As `cellpower632.run`, but every organ shares another part of its day with the others (0.1 to 0.7), and every atlas has rhythms of another size (SD of the log 0.5)."""
    seed, case = job
    limit_threads(1)
    B, rng, n = Z["B"], np.random.default_rng([6326, seed, list(CASES).index(case)]), len(Z["B"].genes)
    kinds = sorted({k for t in B.A.common.values() for k in t})
    u, hit = M.Q.waves(rng, n), rng.random(n) < Q.SHARE
    by_cell = {k: M.Q.waves(rng, n) for k in kinds}
    organ = {(o, k): M.Q.waves(rng, n) for o in B.organs + [None] for k in kinds}
    share = {o: rng.uniform(.1, .7) for o in B.organs + [None]}                        # of the organ's day: gene 1/3, cell type 2/3 of it, the rest its own
    amp = {A.name: np.exp(rng.normal(0, .5)) for A in Z["atlases"]}
    ex, extra = M.Q.W.exchange(B.P.t, rng), []
    size = [Z["amp"][i] * M.Q.per_state(ex[i][0]) for i in range(len(B.P.names))]
    unit = {o: float(np.mean([a for a, q in zip(size, B.organ) if q == o])) for o in B.organs}
    # the shared day has one size in all organs; what an organ adds on its own makes its programme larger
    part = lambda o, k, at, s=1.0, r=1.0: s * (np.sqrt(1 / 3) * u[:, at] * (1 if k is None else 0) + (0 if k is None else np.sqrt(2 / 3) * by_cell[k][:, at])) + (0 if k is None else r * np.sqrt((1 - share[o]) / share[o]) * organ[o, k][:, at])      # noqa: E731
    for i, t in enumerate(B.P.names):
        s, at, o = B.A.common[t].reindex(B.P.genes[i]).fillna(0), B.P.pos[i], B.organ[i]
        b = part(o, None, at)
        for k in s:
            b = b + s[k].to_numpy() * part(o, k, at)
        extra.append((ex[i][0], b * hit[at] * unit[o] * np.sqrt(share[o])))
    B.P.set([x[1] for x in ex], extra)
    B.ahead = dict.fromkeys(B.organs, 0.0)
    B.read()
    mean, every = float(np.mean(list(unit.values()))), np.arange(n)
    ks, kr = CASES[case]

    def fit(A, U, s):
        order, H = A.order(rng), Q.true(A, s, rng)
        out = []
        for x in U:
            o = A.organ if x.has_own else None
            beta = (part(o, None, every, ks) + part(o, x.k, every, ks, kr)) * hit * (unit[o] if o else mean) * np.sqrt(share[o]) * amp[A.name]
            out.append(x.T(*s, order=order, true=H, X=x.plant(beta)))
        return out
    r = look(B, Z["atlases"], 300, rng, fit)
    B.P.set()
    return dict(seed=seed, case=case, share=share, amp=amp, units=r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["store"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=30)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0, ctx = time.time(), mp.get_context("fork")
    POST.mkdir(exist_ok=True)
    Q.setup()
    print(f"{time.time() - t0:.0f} s: ready", flush=True)
    with ctx.Pool(a.jobs) as pool:
        r = pool.map(real, [None, *range(Z["B"].P.n_groups)], chunksize=1)
    pickle.dump(r, open(POST / "real.pkl", "wb"))
    print(f"{time.time() - t0:.0f} s: real", flush=True)
    jobs, out = [(s, c) for s in range(a.runs) for c in CASES], []
    with ctx.Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(planted, jobs)):
            out.append(r)
            if n % 6 == 5:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
                pickle.dump(out, open(POST / "planted.pkl", "wb"))
    pickle.dump(out, open(POST / "planted.pkl", "wb"))
    print(f"{time.time() - t0:.0f} s: done", flush=True)
