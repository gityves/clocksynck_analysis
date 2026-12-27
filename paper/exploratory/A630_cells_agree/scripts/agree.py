"""A630: do the different kinds of supporting cell of an organ agree on how strongly their daily genes swing?

Sizes are the curves of A628 (`loud.sizes`): each kind of cell is read from its own genes, organs compared through genes that the same kind of cell makes in both.
Model: size of cell type c in organ o = m_c + f_o + e_co. Part = var f / (var f + var e), by maximum likelihood over the curves. Test (one-sided): the sizes of two
kinds of cell go together over organs, all pairs of kinds; organs exchanged, for each kind of cell on its own. Kinds of cell read in the same donors may share chance
errors, so the same is read with the two kinds of a pair from people or animals that share nobody: sudden deaths against intensive care, one half of the animals
against the other.

    python agree.py power [--jobs 6] [--runs 40]      # ../output/{power_runs,power}.csv: scatter with no common part, half, all
    python agree.py score                             # ../output/{agree,organs}.csv
"""
import argparse
import itertools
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

OUT, APART = HERE.parents[1] / "output", "no animal in both kinds"
SD = np.r_[.02, np.arange(.05, .81, .05)]
CASES = [(part, scatter) for scatter in ("little", "middle", "much") for part in (0.0, .5, 1.0)]


def smooth(c, sd):
    """Curves (..., U) integrated over a scatter of that SD: log likelihood of the expected value."""
    K = np.exp(-((Q.U[None] - Q.U[:, None]) ** 2) / (2 * sd**2))
    K /= K.sum(1, keepdims=True)
    top = c.max(-1, keepdims=True)
    return np.log(np.maximum(np.exp(c - top) @ K.T, 1e-300)) + top


def part(C_):
    """(part of the variance that is common to the kinds of cell of an organ, SD common, SD own); curves: kinds x organs x U (nan: not read)."""
    ok = np.isfinite(C_).all(-1)
    use = ok.sum(0) >= 2
    C_, ok = C_[:, use], ok[:, use]
    best = (-np.inf, 0, 0)
    for own in SD:
        L = np.where(ok[..., None], smooth(np.where(ok[..., None], C_, 0), own), 0)     # kinds x organs x expected size
        m = np.array([Q.U[np.argmax(v.sum(0))] for v in L])                             # level of a kind of cell: its best without a common part (organs are many)
        L = np.stack([Q.shifted(v, a) for v, a in zip(L, m)])                           # as a function of f
        s = L.sum(0)
        for common in SD:
            w = np.exp(-(Q.U**2) / (2 * common**2))
            w /= w.sum()
            top = s.max(1, keepdims=True)
            v = float(np.sum(np.log(np.exp(s - top) @ w) + top[:, 0]))
            if v > best[0]:
                best = (v, common, own)
    f, e = best[1] ** 2 - SD[0] ** 2, best[2] ** 2 - SD[0] ** 2
    return f / max(f + e, 1e-9), np.sqrt(max(f, 0)), np.sqrt(max(e, 0))


def middle(c):
    """Expected size under a weak prior (SD 0.5) and its weight (0: nothing read), organs x ..."""
    w = np.exp(c - c.max(-1, keepdims=True) - Q.U**2 / (2 * .5**2))
    w /= w.sum(-1, keepdims=True)
    m = (w * Q.U).sum(-1)
    return m, 1 - ((w * Q.U**2).sum(-1) - m**2) / .5**2


def pairs(A, B, perms):
    """Weighted covariance of the sizes of all pairs of kinds (a from A, b from B; kinds x organs x U), summed; one value per exchange (first: as it is)."""
    out = 0.0
    (ma, wa), (mb, wb) = (middle(np.where(np.isfinite(c), c, 0)) for c in (A, B))
    wa, wb = np.where(np.isfinite(A).all(-1), wa, 0), np.where(np.isfinite(B).all(-1), wb, 0)
    centre = lambda m, w: m - (m * w).sum(1, keepdims=True) / np.maximum(w.sum(1, keepdims=True), 1e-9)      # noqa: E731
    za, zb = centre(ma, wa) * wa, centre(mb, wb) * wb
    for a, b in itertools.permutations(range(len(A)), 2):
        k = np.flatnonzero((wa[a] > 0) & (wb[b] > 0))
        if len(k) < 4:
            continue
        # organs of each kind exchanged among those where it is read
        ia, ib = (exchange(perms[c], w[c] > 0) for c, w in ((a, wa), (b, wb)))
        out = out + (za[a][ia] * zb[b][ib]).sum(1)
    return out


def exchange(p, has):
    """Permutations of all organs -> of the organs of `has`, the others stay."""
    out = np.tile(np.arange(len(has)), (len(p), 1))
    k = np.flatnonzero(has)
    out[:, k] = k[np.argsort(np.argsort(p[:, k], 1), 1)]
    return out


def read(T):
    """One-sided p."""
    return float((T >= T[0] - 1e-12).mean())


def curves_of(G, M, split=None):
    """states x kinds x organs x U; `split`: (r, half) of the donors or animals."""
    part_ = {k: None if split is None else g.halves(split[0])[split[1]] for k, g in G.items()}
    name = {id(g): k for k, g in G.items()}
    return np.stack([Q.sizes(M, G, c, lambda g, i, k: g.squares(i, part_[name[id(g)]], k)).state for c in M.cells], 1)


def reading(G, M, n, rng):
    """{what: (part, SD common, SD own, p, kinds of cell and organs)}."""
    perms = [Q.exchanges(len(M.organs), n, rng) for _ in M.cells]
    C_, out = curves_of(G, M), {}
    names = list(G)
    for s, k in enumerate(names):
        out[f"{k}, same {'donors' if len(names) == 2 else 'animals'}"] = *part(C_[s]), pairs(C_[s], C_[s], perms)
    if len(names) == 2:                                                                # one kind from sudden deaths, the other from intensive care
        out["one kind in sudden deaths, the other in intensive care"] = np.nan, np.nan, np.nan, pairs(C_[0], C_[1], perms)
    else:
        T = [pairs(curves_of(G, M, (r, 0))[0], curves_of(G, M, (r, 1))[0], perms) for r in range(3)]
        out[f"{names[0]}, {APART}"] = np.nan, np.nan, np.nan, np.mean(T, 0)
    return out


def animals(R):
    """Both species together (H630.1)."""
    T = [r[3] for k, r in R.items() if k.endswith(APART)]
    return {f"baboon and mouse, {APART}": (np.nan, np.nan, np.nan, T[0] + T[1])} if len(T) == 2 else {}


# ---- power -----------------------------------------------------------------------------------------------------------------------------------


def slopes(z, share, scatter, rng):
    """As `power628.slopes` with s = 0: `share` of the scatter's variance is common to all kinds of cell of an organ."""
    real, total = P.SCATTER, np.hypot(*P.SCATTER[scatter])
    G, M, n = z["G"], z["M"], len(z["M"].organs)
    f = rng.standard_normal(n) * total * np.sqrt(share)
    out = None
    for c in M.cells:                                                                  # one kind of cell after the other, its organs scaled by exp(f + e)
        one = object.__new__(Q.Made)
        one.__dict__.update(M.__dict__ | dict(cells=[c], share={c: M.share[c]}))
        x = np.tile(f + rng.standard_normal(n) * total * np.sqrt(1 - share), (len(G), 1))
        P.SCATTER = {scatter: (1e-6, 1e-6)}
        b = P.slopes(z | dict(M=one, x=np.where(np.isfinite(z["x"]), x, np.nan)), 1.0, scatter, rng)
        P.SCATTER = real
        out = b if out is None else {g: [u + v for u, v in zip(out[g], b[g])] for g in out}
    return out


def run(job):
    seed, (share, scatter) = job
    limit_threads(1)
    R = {}
    for k, z in P.Z.items():
        rng = np.random.default_rng([630, seed, int(10 * share), list(P.SCATTER).index(scatter), P.SETS.index(k)])
        b = slopes(z, share, scatter, rng)
        for n, g in z["G"].items():
            if isinstance(g, Q.Group):
                g.set([(e[0], e[1]) for e in P.W.exchange(g.P.t, rng)], b[n], z["tissue"][n])
            else:
                g.plant(z["still"], b[n], z["tissue"][n], rng)
        R |= reading(z["G"], z["M"], 999, rng)
        for g in z["G"].values():
            g.set() if isinstance(g, Q.Group) else g.reset()
    return [dict(seed=seed, common=share, scatter=scatter, what=w, part=p, sd_common=c, sd_own=e, p=read(T)) for w, (p, c, e, T) in (R | animals(R)).items()]


def power(jobs, runs):
    t0 = time.time()
    for data in P.SETS:
        P.setup(data)
    todo, rows = [(k, c) for k in range(runs) for c in CASES], []
    with mp.get_context("fork").Pool(jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, todo)):
            rows += r
            if n % 20 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(todo)}", flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "power_runs.csv", index=False)
    r = r.assign(found=r.p < .05).groupby(["what", "scatter", "common"]).agg(runs=("seed", "size"), found=("found", "mean"), part=("part", "median"), low=("part", lambda v: v.quantile(.1)), high=("part", lambda v: v.quantile(.9))).round(2)
    r.to_csv(OUT / "power.csv")
    print(r.to_string())


def score():
    R, organs = {}, []
    for j, data in enumerate(P.SETS):
        G, M = P.load(data)
        R |= reading(G, M, 9999, S.rng(630, j))
        C_ = curves_of(G, M)
        for s, k in enumerate(G):
            m, w = middle(np.where(np.isfinite(C_[s]), C_[s], 0))
            organs += [dict(data=k, cell=c, organ=o, size=m[i, q], weight=w[i, q]) for i, c in enumerate(M.cells) for q, o in enumerate(M.organs) if np.isfinite(C_[s][i, q]).all()]
    r = pd.DataFrame([dict(what=w, part=p, sd_common=c, sd_own=e, p=read(T)) for w, (p, c, e, T) in (R | animals(R)).items()])
    r.to_csv(OUT / "agree.csv", index=False)
    pd.DataFrame(organs).to_csv(OUT / "organs.csv", index=False)
    print(r.round(4).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["power", "score"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    power(a.jobs, a.runs) if a.part == "power" else score()
    print(f"{time.time() - t0:.0f} s")
