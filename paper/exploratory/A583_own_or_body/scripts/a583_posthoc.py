"""A583, checks designed after its result was seen (POST HOC).

1. Absolute slopes: outputs per unit of the clock's shared part (R) and per unit of its own departure (o), per group of deaths, so that a
   local share above 1 can be read (L = o / R).
2. The same with 10 axes of cell mix removed.
3. L with one tissue left out at a time (range).
4. Two libraries of one organ, all deaths pooled and centred within group: outputs of one library against the clock of its sister
   (five pairs of A583, and the brain duplicates cerebellum / cerebellar hemisphere and cortex / BA9).

    python a583_posthoc.py      # ../output/{posthoc_slopes,posthoc_sisters}.csv; aggregates only
"""
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path
HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER)]
import numpy as np
import pandas as pd
import a583 as A
from clocksync.config import limit_threads
from clocksync.waveform import Waveform
from common import clock_outputs as C, gtex

TWINS = [("Brain - Cerebellar Hemisphere", "Brain - Cerebellum"), ("Brain - Cortex", "Brain - Frontal Cortex (BA9)")]
N_SETS, N_BOOT, SEED = 100, 1000, 5830
_D: dict = {}


def expression():
    """tissue -> (expression adjusted within group of deaths, group of every donor)."""
    hardy = {h: k for k, v in A.GROUPS.items() for h in v}
    pb, don = gtex.load(hardy=tuple(hardy), genes="all", require_tod=False, min_donors=A.MIN_DONORS)
    twins = {t for p in TWINS for t in p}
    pb = pb[~pb.compartment.str.startswith(A.SKIP) | pb.compartment.isin(twins)]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes, out = list(cols[~cols.duplicated(keep=False)]), {}
    for t, r in pb.groupby("compartment"):
        r = r.set_index("donor")
        g = don.hardy.reindex(r.index).map(hardy).to_numpy()
        E = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5)
        y = E.y.copy()
        for v in np.unique(g):
            k = g == v
            y.loc[k] = E.rows(k).adjusted(don.loc[E.y.index[k], ["age", "male", "ischaemic_h"]]).y
        out[t] = C.Expression(y, E.level, E.counts), g
    return out


def states(task):
    limit_threads(1)
    t, prog, axes = task
    (X, g), j = _D["X"][t], sorted(_D["X"]).index(t)
    w = _D["prog"][prog]
    if isinstance(w, dict):
        w = w.get({"Brain - Cerebellar Hemisphere": "Brain - Cerebellum"}.get(t, t))
        if w is None:
            return t, prog, axes, None
    w = C.restrict(w, X.level.index)
    Z = X.without_axes(axes, exclude=w.genes, labels=g)
    x, q = C._set_terms(Z, C.CLOCK, g)
    Y = np.array([C._set_terms(Z, v, g)[0] for v in (w, *C.matched_programmes(X, w, N_SETS, [SEED, j]))]).T
    return t, prog, axes, (list(X.y.index), x, q, Y)


def parts(s, w=None):
    """(u, z), (r, c): u = o z for the slope o on the own departure, r = R c for the slope R on the shared part."""
    _, R, _, _, (M, N, Q, n, c) = A.shares(s, w)
    r = c[:, None] * R
    u = c[:, None] * (np.einsum("ttp->tp", N) - np.conj(c)[:, None] * r)
    return u, c * (Q - np.abs(c) ** 2), r, c


def slopes(s, rng, use):
    lite = A.States(s.donors, s.tissues, 1)
    lite.x, lite.q, lite.y = s.x, s.q, s.y[:, :, :1]
    nd = len(s.donors)
    u, z, r, c = parts(lite)
    B = [parts(lite, rng.multinomial(nd, np.ones(nd) / nd).astype(float)) for _ in range(N_BOOT)]
    # the rank-one fit leaves a common phase of c free: r and c, u and z turn together, so both slopes are unaffected
    U, Z, Rb, Cb = (np.array([b[k] for b in B]) for k in range(4))
    o, ob, *_ = A.pooled_share(u, z, U, Z, use)
    R, Rbt, *_ = A.pooled_share(r, c, Rb, Cb, use)
    q = lambda v: np.nanquantile(v, [.025, .975])   # noqa: E731
    return dict(o=o[0], o_lo=q(ob)[0], o_hi=q(ob)[1], R=R[0], R_lo=q(Rbt)[0], R_hi=q(Rbt)[1]), ob, Rbt


def build(prog, axes, donors, tissues, group=None):
    s = A.States(donors, tissues, N_SETS + 1)
    for t in tissues:
        d, x, q, Y = _D["S"][(t, prog, axes)]
        k = np.ones(len(d), bool) if group is None else _D["X"][t][1] == group
        s.put(t, list(np.array(d)[k]), x[k], q[k], Y[k])
    return s


def main():
    limit_threads(4)
    warnings.filterwarnings("ignore")
    t = pd.read_csv(PAPER / "exploratory/A582_disease_outputs/output/tissue_programmes.csv")
    own = {k: Waveform(tuple(v.gene), v.amp.to_numpy(float), v.hour.to_numpy(float) * C.W24, name=k) for k, v in t.groupby("tissue") if len(v) >= 50}
    _D.update(X=expression(), prog=dict(shared=C.shared_programme(), tissue=own))
    A.log("expression ready", len(_D["X"]), "tissues")
    with Pool(6) as pool:
        got = pool.map(states, [(t, p, k) for t in sorted(_D["X"]) for p in ("shared", "tissue") for k in (0, 10)], chunksize=1)
    _D["S"] = {(t, p, k): v for t, p, k, v in got if v is not None}
    A.log("states ready")
    rows, sis = [], []
    twins = {t for p in TWINS for t in p}
    for prog in ("shared", "tissue"):
        for axes in (0, 10):
            keep = {}
            for i, g in enumerate(A.GROUPS):
                tissues = [t for t in sorted(_D["X"]) if t not in twins and (t, prog, axes) in _D["S"] and (_D["X"][t][1] == g).sum() >= A.MIN_DONORS]
                donors = sorted({d for t in tissues for d in np.array(_D["S"][(t, prog, axes)][0])[_D["X"][t][1] == g]})
                s = build(prog, axes, donors, tissues, g)
                T, o, boot = A.read(s, np.random.default_rng([SEED, i]), N_BOOT, sisters=False)
                use = T["read"].to_numpy()
                r, ob, Rb = slopes(s, np.random.default_rng([SEED, i, 1]), use)
                keep[g] = (r, ob, Rb)
                loo = []
                for k in np.flatnonzero(use):
                    v = [j for j in range(len(tissues)) if j != k]
                    m = A.States(donors, [tissues[j] for j in v], 1)
                    m.x, m.q, m.y = s.x[:, v], s.q[:, v], s.y[:, v, :1]
                    loo.append(A.read(m, np.random.default_rng([SEED, i, 2]), 200, sisters=False)[1].get("L", np.nan))
                rows.append(dict(programme=prog, axes=axes, group=g, donors=len(donors), **o, **r, L_drop_min=np.nanmin(loo) if loo else np.nan, L_drop_max=np.nanmax(loo) if loo else np.nan))
                A.log(prog, axes, g, {k_: round(float(v_), 2) for k_, v_ in rows[-1].items() if isinstance(v_, float)})
            for g in ("icu", "slow"):
                for name, k in (("o", 1), ("R", 2)):
                    d = keep[g][k] - keep["sudden"][k]
                    rows.append(dict(programme=prog, axes=axes, group=f"{g} - sudden", quantity=name, value=keep[g][0][name] - keep["sudden"][0][name], lo=np.nanquantile(d, .025), hi=np.nanquantile(d, .975)))
            # two libraries of one organ, all deaths
            tissues = [t for t in sorted(_D["X"]) if (t, prog, axes) in _D["S"]]
            donors = sorted({d for t in tissues for d in _D["S"][(t, prog, axes)][0]})
            s = build(prog, axes, donors, tissues)
            old = A.SISTERS
            for label, pairs in (("five organs", old), ("brain duplicates", TWINS), ("all", old + TWINS)):
                A.SISTERS = [p for p in pairs if p[0] in tissues and p[1] in tissues]
                if A.SISTERS:
                    o = A.read(s, np.random.default_rng([SEED, 9]), N_BOOT)[1]
                    sis.append(dict(programme=prog, axes=axes, pairs=label, donors=len(donors), **{k: v for k, v in o.items() if k.startswith("sister")}))
                    A.log(sis[-1])
            A.SISTERS = old
    pd.DataFrame(rows).to_csv(A.OUT / "posthoc_slopes.csv", index=False)
    pd.DataFrame(sis).to_csv(A.OUT / "posthoc_sisters.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print(pd.DataFrame(rows).round(2).to_string(index=False), "\n", pd.DataFrame(sis).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
