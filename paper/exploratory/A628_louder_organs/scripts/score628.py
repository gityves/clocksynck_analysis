"""A628, scoring (once, after the registration is committed).

    python score628.py main            # ../output/{slopes,sizes}.csv: GTEx, baboon, mouse
    python score628.py companions      # ../output/companions.csv: is the organ just measured louder?
    python score628.py checks          # ../output/checks.csv: each organ left out, own genes only, amounts of the cell types left in, strength without the body's clock
    python score628.py <part> blind <folder>      # trial of the code before the registration, strengths handed to other organs
"""
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import loud as Q  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

import power628 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, N = HERE.parents[1] / "output", 9999
ESCAPE = ("KDM6A KDM5C ZFX EIF1AX EIF2S3 DDX3X USP9X UBA1 SMC1A PUDP STS PNPLA4 TXLNG SYAP1 ZRSR2 OFD1 CA5B AP1S2 GEMIN8 TRAPPC2 JPX CDK16 MED14 FUNDC1 MSL3 CXorf38"
          ).split()                                                                    # not silenced on the second X (Balaton 2015, Tukiainen 2017)
row = lambda t, **k: k | dict(zip(("est", "lo", "hi", "p"), t.read())) | dict(organs=t.organs)      # noqa: E731


def rng(*k):
    return np.random.default_rng([628, 628, *k])


def blind():
    """Trial of the code: strengths handed to other organs, before anything is fitted; output elsewhere."""
    global OUT, N
    real, OUT, N = Q.strengths, Path(sys.argv[3]), 999
    r = np.random.default_rng()

    def strengths(M, G, own=False):
        x, p = real(M, G, own), r.permutation(len(M.organs))
        return {k: v[..., p] for k, v in x.items()}
    Q.strengths = strengths


def spread(c):
    """SD of the log amplitude over organs, their errors out (maximum likelihood)."""
    c = c[np.isfinite(c).all(1)]

    def loss(sd):
        K = np.exp(-((Q.U[None] - Q.U[:, None]) ** 2) / (2 * sd**2)) / sd              # mean x U
        return -np.log(np.exp(c) @ K.T).sum(0).max()
    return float(minimize_scalar(loss, bounds=(.03, 1.5), method="bounded").x)


def main():
    rows, size, whole = [], [], {}
    for j, data in enumerate(W.SETS):
        G, M = W.load(data)
        F, x, S = W.fits(G, M, Q.exchanges(len(M.organs), N, rng(j)))
        for (how, cell), t in F.items():
            rows.append(row(t, data=data, reading=how, cell=cell))
        whole[data] = F
        for k in range(len(G)) if data == "gtex" else []:                              # each group of donors alone
            t = Q.Slope([(x["raw"][k], [S[c].state[k] for c in M.cells], Q.TAU["between"])], Q.exchanges(len(M.organs), N, rng(j, k)))
            rows.append(row(t, data=data, reading=f"between, {list(G)[k]}", cell="all"))
        A = G["sudden"].P.atlas if data == "gtex" else G[data].atlas
        P = {c: M.by_organ(M.tissues, [Q.clock_share(A, t, c) if M.share[c][t].notna().any() else np.nan for t in M.tissues]) for c in M.cells}      # clock mRNA made
        for c in M.cells:                                                              # slope if every kind of cell went its own way: its part of the organ's clock, and what others add to its genes
            k = np.isfinite(S[c].between).all(1) & np.isfinite(x["between"])
            if k.sum() >= 4:
                own, share, leak = spread(S[c].between[k]), float(np.nanmean(P[c][k])), 1 - float(np.nanmean(M.share[c]))
                rows.append(dict(data=data, reading="every cell its own way", cell=c, est=share * own**2 / np.var(x["between"][k], ddof=1) + leak, organs=int(k.sum()), spread=own, share=share, leak=leak))
            for what in ("between", "change") if data == "gtex" else ("between",):
                v = getattr(S[c], what)
                for o in np.flatnonzero(np.isfinite(v).all(1)):
                    near = Q.U[v[o] > v[o].max() - .5]
                    size.append(dict(data=data, reading=what, cell=c, organ=M.organs[o], log_strength=x[what][o], log_size=Q.U[np.argmax(v[o])], lo=near.min(), hi=near.max(), share=P[c][o]))
        print(data, flush=True)
    rows += [row(t, data=name, reading=how, cell=cell) for name, f in W.pooled(whole).items() for (how, cell), t in f.items()]
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "slopes.csv", index=False)
    pd.DataFrame(size).to_csv(OUT / "sizes.csv", index=False)
    print(r.round(3).to_string())


def blocks(x, curves, tau=1.0):
    """between and change together, from a list of `Sizes`."""
    return [(x[h], [getattr(s, h) for s in curves], Q.TAU[h] * tau) for h in ("between", "change")]


def companions():
    """The same genes in the same organs, read for what else differs between donors; and known differences between women and men, equal in all organs."""
    G, M = W.load("gtex")
    x, perm, rows, K = Q.strengths(M, G), Q.exchanges(len(M.organs), N, rng(10)), [], {}
    clock = {c: Q.sizes(M, G, c, lambda g, i, k: g.squares(i)) for c in M.cells}
    seen = {}

    def trait(name):
        def values(g, i, c):
            if (g.group, i) not in seen:
                seen[g.group, i] = g.traits(i)
            b, v = seen[g.group, i].get(name, (np.full(len(g.genes[i]), np.nan),) * 2)
            return b**2, v
        return values

    for name in Q.TRAITS:
        K[name] = {c: Q.sizes(M, G, c, trait(name), axes=1) for c in M.cells}
    K["the rest of the variance"] = {c: Q.sizes(M, G, c, lambda g, i, k: (g.rest(i),), how=Q.level) for c in M.cells}
    for name, S in K.items():
        for how in ("between", "change", "both"):
            b = [q for h, q in zip(("between", "change"), blocks(x, S.values())) if how in (h, "both")]
            rows.append(row(Q.Slope(b, perm), companion=name, reading=how, what="its own slope"))
    differ = lambda names: [(x[h], [Q.contrast(getattr(clock[c], h), getattr(K[n][c], h)) for n in names for c in M.cells], Q.TAU[h] * np.sqrt(2)) for h in ("between", "change")]      # noqa: E731
    for name, names in [(n, [n]) for n in K] + [("age, sex, time after death, RNA quality together", Q.TRAITS)]:
        for how in ("between", "change", "both"):
            rows.append(row(Q.Slope([b for h, b in zip(("between", "change"), differ(names)) if how in (h, "both")], perm), companion=name, reading=how, what="clock minus it"))
    col = []
    for s, g in enumerate(G.values()):
        for i, t in enumerate(g.names):
            f = g.traits(i, ESCAPE).get("male")
            if f is not None and np.isfinite(f[0]).sum() >= Q.LEAST:
                col.append((s, g.organ[i], f))
    E = Q.Sizes(M, G, col, Q.common_factor)
    pd.DataFrame(E.u.T, index=M.organs, columns=list(G)).round(3).to_csv(OUT / "women_men.csv")
    print("genes of the second X: misfit", round(E.fit["chi"], 2), "effects", pd.Series(E.fit["effect"], ESCAPE).round(2).to_dict())
    for how in ("between", "change", "both"):
        b = [q for h, q in zip(("between", "change"), blocks(x, [E], .5)) if how in (h, "both")]
        rows.append(row(Q.Slope(b, perm), companion="women against men, genes of the second X", reading=how, what="its own slope"))
    for r in rows:
        r["data"] = "gtex"
    for j, data in enumerate(W.SETS[1:]):                                              # animals: the rest of the variance
        G, M = W.load(data)
        g, x, perm = G[data], Q.strengths(M, G), Q.exchanges(len(M.organs), N, rng(11, j))
        S, R = ({c: Q.sizes(M, G, c, f, how=how) for c in M.cells} for f, how in ((lambda g, i, k: g.squares(i, None, k), None), (lambda g, i, k: (g.rest(i, None, k),), Q.level)))
        for what, C_, tau in (("its own slope", [v.between for v in R.values()], 1), ("clock minus it", [Q.contrast(S[c].between, R[c].between) for c in M.cells], np.sqrt(2))):
            rows.append(row(Q.Slope([(x["between"], C_, Q.TAU["between"] * tau)], perm), data=data, companion="the rest of the variance", reading="between", what=what))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "companions.csv", index=False)
    print(r.round(3).to_string())


def checks():
    m, rows = Q.X.meta(), []
    import maps628 as MP
    A = MP.atlas()
    G = {g: Q.Group(g, A, m) for g in Q.STATES}
    M = Q.Made(G, A)
    x, perm = Q.strengths(M, G), Q.exchanges(len(M.organs), N, rng(20))
    read = lambda G, M: {c: Q.sizes(M, G, c, lambda g, i, k: g.squares(i)) for c in M.cells}      # noqa: E731

    def add(name, x, S, cells=Q.CELLS, perm=perm):
        for how in ("between", "change", "both"):
            b = [q for h, q in zip(("between", "change"), blocks(x, [S[c] for c in cells])) if how in (h, "both")]
            rows.append(row(Q.Slope(b, perm), check=name, reading=how))

    S = read(G, M)
    add("as registered", x, S)
    for j, o in enumerate(M.organs):
        add(f"without {o}", x | {h: np.where(np.arange(len(M.organs)) == j, np.nan, x[h]) for h in ("between", "change")}, S)
    y = Q.strengths(M, G, own=True)
    add("strength of the organ's clock without the body's", y, S)
    agree = lambda a, b: np.corrcoef(a[k := np.isfinite(a) & np.isfinite(b)], b[k])[0, 1]      # noqa: E731
    print("strength with and without the body's clock agree over organs:", {h: round(float(agree(x[h], y[h])), 2) for h in ("between", "change")})
    strict = Q.Made(G, A, strict=True)
    add("own genes only", x, read(G, strict), [c for c in strict.cells if len(strict.share[c])], Q.exchanges(len(strict.organs), N, rng(21)))
    raw = {g: Q.Group(g, A, m, amounts=False) for g in Q.STATES}
    add("amounts of the cell types left in", Q.strengths(M, raw), read(raw, M))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "checks.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(3 if len(sys.argv) > 2 else 6)
    t0 = time.time()
    if len(sys.argv) > 2:
        blind()
    dict(main=main, companions=companions, checks=checks)[sys.argv[1]]()
    print(f"{time.time() - t0:.0f} s")
