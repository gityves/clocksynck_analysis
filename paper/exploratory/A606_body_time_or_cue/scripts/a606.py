"""A606 (registered in paper/docs/registered_experiments.md): do outputs go with the body's time, or with a cue that has a daily rhythm? GTEx, three
disjoint sets of organs per donor: outputs y from one, the body's time h (clock genes) from a second, the cue's activity g (transcription factor
activity, clock genes and outputs left out) from a third. No library is shared.

With y = r B + c G (B: body time, G: cue): E = share of the outputs' link to B that is carried by G. From cross-covariances only:
    F = cov(y, g).cov(g, h) / V / tr cov(y, h),   F0 = |cov(g, h)|^2 / V / tr cov(h, h'),   E = (F - F0) / (1 - F0)
V = cov(g, g') and tr cov(h, h') between the two halves of the other organs: free of noise. F0: what a cue correlated with the body's time
takes over although outputs do not use it.

    python a606.py gate                  # does the glucocorticoid receptor's activity rise after dexamethasone?
    python a606.py power [--jobs 8]      # cue and clock states only, simulated outputs
    python a606.py score
"""
import argparse
import json
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / f) for f in ("A343_dex_acute/scripts", "A583_own_or_body/scripts")] + [str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a583 as G  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import tf_activity as T  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_BOOT, SPLITS, N_SETS = 606, 1000, 10, 200
GR4 = ("FKBP5", "TSC22D3", "ZBTB16", "KLF9")
CUES = ("NR3C1", "HSF1", "SRF", "CREB1", "PPARA", "FOXO1")
CLOCK_TF = ("ARNTL", "CLOCK", "NPAS2", "NR1D1", "RORA", "RORC", "CRY1", "DBP", "TEF", "HLF", "NFIL3", "BHLHE40", "BHLHE41")
GROUPS = ("sudden", "icu", "slow")


def left_out():
    return set(CLOCK_GENES) | set(C.CLOCK_LIKE) | set(C.shared_programme().genes) | set(GR4)


# ---- gate ---------------------------------------------------------------------------------------------------------------------------


def stage_gate(_):
    import power_a343 as PW
    t, ex, B, rng, rows = PW.samples(), PW.load("exon"), T.binding(), np.random.default_rng(SEED), []
    for tis, name in (("A", "fat"), ("L", "liver")):
        p = PW.primary(t, tis)
        p = p[p.same]
        runs = p.run_N.tolist() + p.run_S.tolist()
        X = C.Expression.from_counts(ex[runs].T, min_cpm=5)
        A = T.activity(X.y, B, left_out(), labels=np.tile(p.strand_N.to_numpy(), 2))
        for arm in ("DEX", "NO_DEX"):
            q = p[p.dex == arm]
            if len(q) < 5:
                continue
            d = A.loc[q.run_S].to_numpy() - A.loc[q.run_N].to_numpy()
            tt = d.mean(0) / (d.std(0, ddof=1) / np.sqrt(len(q)))
            flips = rng.choice([-1, 1], (10000, len(q))) @ d / len(q)
            for j, f in enumerate(A.columns):
                rows.append(dict(tissue=name, arm=arm, patients=len(q), factor=f, change=d[:, j].mean(), t=tt[j], p_rise=(1 + np.sum(flips[:, j] >= d[:, j].mean())) / 10001, rank_from_top=int(1 + np.sum(tt > tt[j])), factors=len(tt)))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "gate_factors.csv", index=False)
    g = R[(R.factor == "NR3C1")]
    print(g.round(4).to_string(index=False))
    for (a, b), q in R.groupby(["tissue", "arm"]):
        print(a, b, "highest:", ", ".join(q.nlargest(8, "t").factor), "| lowest:", ", ".join(q.nsmallest(5, "t").factor))
    k = g[(g.tissue == "fat") & (g.arm == "DEX")].iloc[0]
    ok = dict(patients=int(k.patients), t=float(k.t), p=float(k.p_rise), rank=int(k.rank_from_top), factors=int(k.factors), passed=bool(k.p_rise < .05 and k.rank_from_top <= .1 * k.factors))
    (OUT / "gate_gr.json").write_text(json.dumps(ok, indent=1))
    print(ok)


# ---- states -------------------------------------------------------------------------------------------------------------------------


def load(group, sets, B, axes=0):
    """donors x tissues: clock x, outputs y (programme, companions), activities a (z-scored within tissue)."""
    from common import gtex
    warnings.filterwarnings("ignore")
    pb, don = gtex.load(hardy=G.GROUPS[group], genes="all", require_tod=False, min_donors=G.MIN_DONORS)
    pb = pb[~pb.compartment.str.startswith(G.SKIP)]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth", "stratum", "n_cells")])
    genes, shared = list(cols[~cols.duplicated(keep=False)]), C.shared_programme()
    donors, tissues = sorted(pb.donor.unique()), sorted(pb.compartment.unique())
    x, a = np.full((len(donors), len(tissues)), np.nan, complex), np.full((len(donors), len(tissues), B.shape[1]), np.nan)
    y = np.full((len(donors), len(tissues), sets + 1), np.nan, complex)
    for j, t in enumerate(tissues):
        r = pb[pb.compartment == t].set_index("donor")
        X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.index, ["age", "male", "ischaemic_h"]])
        i, w, z = [donors.index(d) for d in r.index], C.restrict(shared, X.level.index), np.zeros(len(r))
        Y = X.without_axes(min(axes, len(r) // 8), exclude=w.genes)
        x[i, j] = C._set_terms(Y, C.CLOCK, z)[0]
        y[i, j] = np.array([C._set_terms(Y, v, z)[0] for v in (w, *C.matched_programmes(X, w, sets, [SEED, j]))]).T
        a[i, j] = T.activity(X.y, B, left_out()).to_numpy()
    return dict(donors=donors, tissues=tissues, organ=np.array([G.organ(t) for t in tissues]), x=x, y=y, a=a)


def splits(organ, j, rng):
    o = np.array([v for v in np.unique(organ) if v != organ[j]])
    o = rng.permutation(o)
    return np.flatnonzero(np.isin(organ, o[: len(o) // 2])), np.flatnonzero(np.isin(organ, o[len(o) // 2:]))


def mean(v, k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.nanmean(v[:, k], axis=1)


def shares(S, W, seed=1, n_splits=SPLITS, cols=(0,)):
    """E (rows of W x factors), reliability V and F0; for each output column in `cols`."""
    rng, cols = np.random.default_rng([SEED, seed]), list(cols)
    nf = S["a"].shape[2]
    N, H, V, b, gh = [0] * len(cols), [0] * len(cols), 0, 0, 0
    for j in range(len(S["tissues"])):
        for _ in range(n_splits):
            A, B = splits(S["organ"], j, rng)
            hA, hB, gA, gB = mean(S["x"], A), mean(S["x"], B), mean(S["a"], A), mean(S["a"], B)
            k = np.isfinite(S["y"][:, j, 0]) & np.isfinite(hA) & np.isfinite(hB) & np.isfinite(gA[:, 0]) & np.isfinite(gB[:, 0])
            if k.sum() < 30:
                continue
            w = W[:, k]
            n0 = float(k.sum())
            w = w / np.maximum(w.sum(1, keepdims=True), 1e-9)
            v = lambda z: np.stack([z[k].real, z[k].imag], 1)                          # noqa: E731, B023
            cov = lambda p, q: np.einsum("rn,na,nb->rab", w, p, q, optimize=True) - np.einsum("rn,na->ra", w, p)[:, :, None] * np.einsum("rn,nb->rb", w, q)[:, None, :]      # noqa: E731, B023
            a1, a2, h1, h2 = gA[k], gB[k], v(hA), v(hB)
            c12, c21 = cov(h1, a2), cov(h2, a1)                                        # 2 x factors: time from one half, cue from the other
            V = V + n0 * (np.einsum("rn,nf,nf->rf", w, a1, a2, optimize=True) - (w @ a1) * (w @ a2))
            b = b + n0 * np.trace(cov(h1, h2), axis1=1, axis2=2)
            gh = gh + n0 * np.einsum("raf,raf->rf", c12, c21)
            for i, c in enumerate(cols):
                yv = v(S["y"][:, j, c])
                N[i] = N[i] + n0 * (np.einsum("raf,raf->rf", cov(yv, a2), c12) + np.einsum("raf,raf->rf", cov(yv, a1), c21)) / 2
                H[i] = H[i] + n0 * np.trace(cov(yv, h1) + cov(yv, h2), axis1=1, axis2=2) / 2
    tot = n_tot(S, W, seed, n_splits)
    V, b, gh = V / tot, b / tot, gh / tot
    F0 = gh / V / b[:, None]
    E = [((n / tot) / V / (h / tot)[:, None] - F0) / (1 - F0) for n, h in zip(N, H)]
    return np.array(E), V, F0, np.array(H) / tot, b


def n_tot(S, W, seed, n_splits):
    rng, n = np.random.default_rng([SEED, seed]), 0.0
    for j in range(len(S["tissues"])):
        for _ in range(n_splits):
            A, B = splits(S["organ"], j, rng)
            k = np.isfinite(S["y"][:, j, 0]) & np.isfinite(mean(S["x"], A)) & np.isfinite(mean(S["x"], B))
            n += k.sum() if k.sum() >= 30 else 0
    return n


def boot(n, B, seed):
    return np.vstack([np.ones(n), np.random.default_rng([SEED, seed, 7]).multinomial(n, np.ones(n) / n, size=B)]).astype(float)


# ---- power --------------------------------------------------------------------------------------------------------------------------


def _one(task):
    limit_threads(1)
    P, E, seed = task
    rng = np.random.default_rng([SEED, 11, seed])
    cn = lambda *s: (rng.standard_normal(s) + 1j * rng.standard_normal(s)) / np.sqrt(2)      # noqa: E731
    have, (n, t) = P["have"], P["have"].shape
    B = cn(n)
    g = P["rho"] * np.sqrt(2) * B.real + np.sqrt(max(1 - P["rho"] ** 2, 0)) * rng.standard_normal(n)      # cue: unit variance, correlation rho with one axis of the body's time
    q = P["rho"] / np.sqrt(2)                                                          # cov(g, B)
    al = E / (1 - E) / max(q, 1e-3)
    x = np.sqrt(P["b"]) * (B[:, None] + P["sx"] * cn(n, t))
    a = g[:, None] + P["sg"] * rng.standard_normal((n, t))
    s = (B + al * g) * P["link"] / (1 + al * q)                                        # the same link to the body's time for every E
    rest = max(P["vy"] - np.mean(np.abs(s) ** 2), .2 * P["vy"])
    y = s[:, None] + np.sqrt(rest) * cn(n, t)
    S = dict(tissues=P["tissues"], organ=P["organ"], x=np.where(have, x, np.nan), y=np.where(have, y, np.nan)[:, :, None], a=np.where(have, a, np.nan)[:, :, None])
    e = shares(S, boot(n, 200, seed), seed, 3)[0][0][:, 0]
    return e[0], np.nanquantile(e[1:], .025), np.nanquantile(e[1:], .975)


def stage_power(a):
    B = T.binding()
    j, rows, gate = list(B.columns).index("NR3C1"), [], {}
    for grp in GROUPS:
        S = load(grp, 0, B)
        S["a"] = S["a"][:, :, [j]]
        n = len(S["donors"])
        _, V, F0, _, b = shares(S, np.ones((1, n)))
        have, vy = np.isfinite(S["x"]), float(np.nanmean(np.abs(S["y"][:, :, 0]) ** 2))
        vx = float(np.nanmean(np.abs(S["x"]) ** 2))
        rho2 = float(np.clip(2 * F0[0, 0], 0, .98))                                    # F0 = rho^2 / 2 for one real cue against a round body time
        P = dict(have=have, tissues=S["tissues"], organ=S["organ"], rho=np.sqrt(rho2), b=float(b[0]), sx=np.sqrt(max(vx / b[0] - 1, 0)), sg=np.sqrt(max(1 / max(V[0, 0], .02) - 1, 0)), vy=vy, link=G_LINK(grp) * np.sqrt(b[0]))
        res = {}
        with Pool(a.jobs) as pl:
            for E in (0.0, .3, .6):
                Z = np.array(pl.map(_one, [(P, E, 1000 * int(10 * E) + i) for i in range(100)], chunksize=5))
                res[E] = dict(median=np.median(Z[:, 0]), sd=np.std(Z[:, 0]), covered=np.mean((Z[:, 1] <= E) & (E <= Z[:, 2])), above0=np.mean(Z[:, 1] > 0), below_half=np.mean(Z[:, 2] < .5))
                rows.append(dict(group=grp, donors=n, reliability=V[0, 0], F0=F0[0, 0], rho=np.sqrt(rho2), E=E, **res[E]))
        gate[grp] = dict(bias=float(max(abs(res[e]["median"] - e) for e in res)), covered=float(min(r["covered"] for r in res.values())), false_calls=float(res[0.0]["above0"]), power_03=float(res[.3]["above0"]), power_06=float(res[.6]["above0"]), excludes_half=float(res[0.0]["below_half"]))
        gate[grp]["passed"] = bool(gate[grp]["bias"] <= .1 and gate[grp]["covered"] >= .9 and gate[grp]["false_calls"] <= .05 and gate[grp]["power_06"] >= .8)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "power.csv", index=False)
    (OUT / "gate.json").write_text(json.dumps(gate, indent=1))
    print(R.round(3).to_string(index=False), json.dumps(gate, indent=1))


def G_LINK(grp):
    t = pd.read_csv(HERE.parents[2] / f"A583_own_or_body/output/tissues_{grp}_shared.csv")
    return float(t["R"].abs().median())


# ---- score --------------------------------------------------------------------------------------------------------------------------


def stage_score(_):
    gate, gr = json.loads((OUT / "gate.json").read_text()), json.loads((OUT / "gate_gr.json").read_text())
    if not gr["passed"]:
        sys.exit("the glucocorticoid activity does not pass its gate: not scored")
    B, rows = T.binding(), []
    for grp in GROUPS:
        if not gate[grp]["passed"]:
            continue
        for axes in (0, 10):
            S = load(grp, N_SETS, B, axes)
            n = len(S["donors"])
            E, V, F0, H, b = shares(S, boot(n, N_BOOT, 1))
            comp = shares(S, np.ones((1, n)), cols=range(1, N_SETS + 1))[3][:, 0]
            e = E[0]
            for f, name in enumerate(B.columns):
                rows.append(dict(group=grp, axes=axes, donors=n, factor=name, kind="cue" if name in CUES else "clock" if name in CLOCK_TF else "other", E=e[0, f], lo=np.nanquantile(e[1:, f], .025), hi=np.nanquantile(e[1:, f], .975),
                                 F0=F0[0, f], reliability=V[0, f], link=H[0, 0], link_companion_q95=np.quantile(comp, .95)))
    R = pd.DataFrame(rows)
    ok = R.reliability >= .1
    R["rank_from_top"] = R[ok].groupby(["group", "axes"]).E.rank(ascending=False)
    R["factors_read"] = ok.groupby([R["group"], R["axes"]]).transform("sum")
    R.to_csv(OUT / "a606.csv", index=False)
    pd.set_option("display.width", 220)
    print(R[R.kind != "other"].round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("gate", "power", "score"))
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(exist_ok=True)
    globals()["stage_" + a.stage](a)
