"""A605 (registered in paper/docs/registered_experiments.md): do the outputs of inflamed skin go with the lesion's own clock or with that of the
same person's uninvolved skin? y = a x_own + b x_other, both clocks free of their genes' noise.

    python a605.py duplicates            # samples shared between the trials and the cohorts read before
    python a605.py power [--jobs 8]      # simulated pairs; only nuisance moments of the known cohorts are used
    python a605.py score [--jobs 8]      # runs only if the gate of `power` is passed
"""
import argparse
import json
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[2] / "A597_own_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SHARED = HERE.parents[2] / "A597_own_outputs/output/shared_samples.csv"
N_SETS, N_BOOT, SEED, MIN_PAIRS, SAME = 200, 2000, 605, 8, K.SAME_PERSONS
LEFT_OUT = {"c601_gse106992"}                       # = GSE30999 (A597)
CLASSES = ("psoriasis", "atopic dermatitis")
_T: list = []


def meta(b):
    return pd.read_csv(ROOT / b / "meta.csv", low_memory=False, dtype={"sample": str, "person": str})


def known():
    """The 660 pairs of the A582 follow-up and of A600."""
    old = [c for c in K.CONTRASTS + K.SECOND if c["design"] == "pairs" and c["cls"] == "skin"]
    new = [c for c in K.new_cohorts(ROOT, shared=SHARED) if c["design"] == "pairs" and c["cls"] in CLASSES]
    return [dict(name=c["name"], cls="psoriasis" if "psoriasis" in c["name"] else "atopic dermatitis", c=c) for c in old + new]


def trials(drop=()):
    """Lesion and uninvolved skin before treatment, trials of A601. drop: (bundle, person) read before."""
    week = lambda m: pd.to_numeric(m.week, errors="coerce")                            # noqa: E731
    out = []
    for f in sorted(ROOT.glob("c601_*/bundle.json")):
        b, j = f.parent.name, json.loads(f.read_text())
        if b in LEFT_OUT or j["cls"] not in CLASSES or not (f.parent / "meta.csv").exists():
            continue
        gone = {p for x, p in drop if x == b}
        at = lambda t, gone=gone: (lambda m: ((m.tissue == t) & (week(m) == 0) & ~m.person.isin(gone)).to_numpy())        # noqa: E731
        c = K.TX(f"{j['cls']} (GSE{b.split('gse')[1]})", j["cls"], b, dict(case=at("skin lesional"), control=at("skin uninvolved")), "baseline", gtex=K.SKIN)
        n = K.select(meta(b), c)[1].sum() if at("skin lesional")(meta(b)).any() and at("skin uninvolved")(meta(b)).any() else 0
        if n >= MIN_PAIRS:
            out.append(dict(name=c["name"], cls=j["cls"], c=c, n=int(n)))
    return out


def dropped():
    d = pd.read_csv(OUT / "duplicates.csv", dtype=str)
    return set(zip(d.bundle, d.person))


# ---- duplicates -------------------------------------------------------------------------------------------------------------------


def stage_duplicates(_):
    from shared_samples import profiles
    T, old = trials(), {c["c"]["bundle"] for c in known()} | {"skin_pso_gse30999", "tx_skin_gse53552", "tx_skin_gse85034", "tx_skin_gse268958", "tx_skin_gse99802", "tx_skin_gse140684"}
    P = {b: profiles(b) for b in sorted(old | {t["c"]["bundle"] for t in T})}
    rows, top = [], []
    order = [t["c"]["bundle"] for t in T]
    for i, b in enumerate(order):
        who = meta(b).set_index("sample").person
        for o in sorted(old) + order[:i]:                                             # of two trials the later one in the list loses the person
            g = P[b].columns.intersection(P[o].columns)
            if len(g) < 1000:
                top.append(dict(bundle=b, other=o, genes=len(g), top=np.nan))
                continue
            u, v = (P[k][g].to_numpy() for k in (b, o))
            u, v = ((w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True) for w in (u, v))
            r = (u @ v.T / len(g)).max(1)
            top.append(dict(bundle=b, other=o, genes=len(g), top=float(r.max())))
            rows += [dict(bundle=b, person=who[str(s)], other=o, r=float(x)) for s, x in zip(P[b].index, r) if x > SAME]
    pd.DataFrame(rows, columns=["bundle", "person", "other", "r"]).drop_duplicates(["bundle", "person"]).to_csv(OUT / "duplicates.csv", index=False)
    top = pd.DataFrame(top).sort_values("top", ascending=False)
    top.to_csv(OUT / "duplicates_top.csv", index=False)
    print(top.head(25).round(3).to_string(index=False))
    left = trials(dropped())
    for c in CLASSES:
        print(c, {t["name"]: t["n"] for t in left if t["cls"] == c}, sum(t["n"] for t in left if t["cls"] == c))


# ---- moments ----------------------------------------------------------------------------------------------------------------------


def cohort(i):
    """Moments of one cohort: replicate 0 = estimate, the others resample pairs. u[s][k]: outputs of side s against clock of side k."""
    t, axes, sets, no_nr1d1 = _T[i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    c = t["c"]
    m, case, _ = K.select(meta(c["bundle"]), c)
    X = A.expression(c["bundle"], m["sample"]).adjusted(A.covariates(m))
    genes = X.level.index[X.level.index != "NR1D1"] if no_nr1d1 else X.level.index
    clock, w = C.restrict(C.CLOCK, genes), C.restrict(A._P["shared"], X.level.index)
    if len(w.genes) < A.MIN_GENES or len(clock.genes) < A.MIN_CLOCK - no_nr1d1:
        return None
    lab = case.astype(int)
    Z = X.without_axes(min(axes, len(case) // 8), exclude=w.genes, labels=lab)
    x, q = C._set_terms(Z, clock, lab)
    y = np.array([C._set_terms(Z, v, lab)[0] for v in (w, *C.matched_programmes(X, w, sets, [SEED, i]))]).T
    side = dict(L=np.flatnonzero(case), N=np.flatnonzero(~case))
    assert (m.person.to_numpy()[side["L"]] == m.person.to_numpy()[side["N"]]).all()
    n, scale = len(side["L"]), float(np.mean(np.abs(x) ** 2))
    W = np.vstack([np.ones(n), np.random.default_rng([SEED, i, 1]).multinomial(n, np.ones(n) / n, size=N_BOOT)]) / n
    cov = lambda a, b, W: (W @ (a * np.conj(b)) - (W @ a) * np.conj(W @ b)).real / scale                       # noqa: E731
    out = dict(name=t["name"], cls=t["cls"], n=n, axes=axes, D=cov(x[side["L"]], x[side["N"]], W))
    for s, k in side.items():
        out["S" + s] = (W @ q[k] - np.abs(W @ x[k]) ** 2) / scale
        out["X" + s], out["Y" + s] = float(np.mean(np.abs(x[k]) ** 2)) / scale, float(np.mean(np.abs(y[k, 0]) ** 2)) / scale
        for r, j in side.items():
            out["u" + s + r] = cov(y[k, 0], x[j], W)
            out["c" + s + r] = np.array([cov(y[k, p], x[j], W[:1])[0] for p in range(1, y.shape[1])])
    return out


def pooled(R):
    """Two-clock reading over cohorts: moments pooled with weight = pairs, then solved once."""
    n = np.array([r["n"] for r in R], float)
    s = lambda k: sum(w * r[k] for w, r in zip(n, R)) / n.sum()                       # noqa: E731
    SL, SN, D, o = s("SL"), s("SN"), s("D"), dict(cohorts=len(R), pairs=int(n.sum()))
    o["corr"] = float(D[0] / np.sqrt(max(SL[0] * SN[0], 1e-12)))
    q = lambda v: (float(np.nanquantile(v[1:], .025)), float(np.nanquantile(v[1:], .975)))                       # noqa: E731
    for side, own, oth, S1, S2 in (("L", "L", "N", SL, SN), ("N", "N", "L", SN, SL)):
        T = C.two_clocks(S1, S2, D, s("u" + side + own), s("u" + side + oth))
        for k in ("a", "b", "sign"):
            o |= {f"{side}_{k}": float(T[k][0]), f"{side}_{k}_lo": q(T[k])[0], f"{side}_{k}_hi": q(T[k])[1]}
        d = T["a"] - T["b"]
        o |= {f"{side}_diff": float(d[0]), f"{side}_diff_lo": q(d)[0], f"{side}_diff_hi": q(d)[1]}
        o[f"{side}_boot"] = d
        if "c" + side + own in R[0]:
            cs = C.two_clocks(S1[0], S2[0], D[0], s("c" + side + own), s("c" + side + oth))["sign"]
            o |= {f"{side}_companion_lo": float(np.quantile(cs, .025)), f"{side}_companion_hi": float(np.quantile(cs, .975))}
    d = o.pop("L_boot") - o.pop("N_boot")                                              # lesion against uninvolved outputs: own minus other clock
    return o | dict(L_minus_N=float(d[0]), L_minus_N_lo=q(d)[0], L_minus_N_hi=q(d)[1])


# ---- power ------------------------------------------------------------------------------------------------------------------------


def simulate(P, sizes, truth, rng, reps=400, boot=300):
    """Pairs with the known cohorts' clock variances, clock correlation, gene noise and output variance. truth: (a, b, library): library =
    share of the lesion clock's variance that is the sample's quality, not time, and moves the outputs by the same factor."""
    a, b, lib = truth
    N, est, call, cover = int(sum(sizes)), [], [], []
    cn = lambda *s: (rng.standard_normal(s) + 1j * rng.standard_normal(s)) / np.sqrt(2)                          # noqa: E731
    r = min(P["corr"], .98)
    for _ in range(reps):
        z = cn(3, N)
        tN = np.sqrt(P["SN"]) * z[0]
        tL = np.sqrt(P["SL"] * (1 - lib)) * (r * z[0] + np.sqrt(1 - r**2) * z[1])
        e = np.sqrt(P["SL"] * lib) * z[2]
        gene = (P["XL"] - P["SL"], P["XN"] - P["SN"])
        xL, xN = tL + e + np.sqrt(gene[0]) * cn(N), tN + np.sqrt(gene[1]) * cn(N)
        noise = [g * rng.chisquare(2 * P["genes"], N) / (2 * P["genes"]) for g in gene]
        signal = a * tL + b * tN + P["g"] * e * (lib > 0)
        y = signal + np.sqrt(max(P["YL"] - np.mean(np.abs(signal) ** 2), .1 * P["YL"])) * cn(N)
        W = np.vstack([np.ones(N), rng.multinomial(N, np.ones(N) / N, size=boot)]) / N
        cov = lambda u, v: (W @ (u * np.conj(v)) - (W @ u) * np.conj(W @ v)).real      # noqa: E731
        T = C.two_clocks(W @ (np.abs(xL) ** 2 - noise[0]) - np.abs(W @ xL) ** 2, W @ (np.abs(xN) ** 2 - noise[1]) - np.abs(W @ xN) ** 2, cov(xL, xN), cov(y, xL), cov(y, xN))
        lo, hi = np.nanquantile(T["sign"][1:], [.025, .975])
        call.append(1 if lo > 0 else -1 if hi < 0 else 0)
        d = T["a"] - T["b"]
        est.append(d[0])
        l2, h2 = np.nanquantile(d[1:], [.025, .975])
        cover.append(l2 <= a - b <= h2)
    call = np.array(call)
    return dict(truth=a - b, median=float(np.median(est)), sd=float(np.subtract(*np.quantile(est, [.75, .25])) / 1.349), coverage=float(np.mean(cover)),
                called_own=float(np.mean(call == 1)), called_other=float(np.mean(call == -1)))


def stage_power(a):
    _T.extend((t, 10, 1, False) for t in known())
    with Pool(a.jobs) as pl:
        R = [r for r in pl.map(cohort, range(len(_T)), chunksize=1) if r]
    n = np.array([r["n"] for r in R], float)
    s = lambda k: float(sum(w * np.ravel(r[k])[0] for w, r in zip(n, R)) / n.sum())   # noqa: E731
    P = {k: s(k) for k in ("SL", "SN", "XL", "XN", "YL", "YN", "D")}
    P |= dict(corr=P["D"] / np.sqrt(P["SL"] * P["SN"]), g=s("uNN") / P["SN"], genes=12, pairs_known=int(n.sum()))      # g: own-clock gain of uninvolved skin (A582)
    pd.Series(P).to_csv(OUT / "power_inputs.csv")
    print(pd.Series(P).round(3).to_string())
    conf = [t["n"] for t in trials(dropped())]
    rng, rows = np.random.default_rng(SEED), []
    for label, sizes in (("trials", conf), ("known", list(n.astype(int))), ("both", conf + list(n.astype(int)))):
        for link in (1.0, .55):
            g = P["g"] * link
            for truth, ab in (("all own", (g, 0, 0)), ("all other", (0, g, 0)), ("half and half", (g / 2, g / 2, 0)), ("all other, library 0.2", (0, g, .2))):
                for corr in ((P["corr"], "read"), (.5, "0.5"), (.8, "0.8")):
                    r = simulate(P | dict(corr=corr[0]), sizes, ab, rng)
                    k = lambda v: v / g                                               # noqa: E731
                    rows.append(dict(set=label, pairs=sum(sizes), link=link, truth=truth, clocks_corr=corr[1], truth_diff=k(r["truth"]), median=k(r["median"]), sd=k(r["sd"]), **{x: r[x] for x in ("coverage", "called_own", "called_other")}))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "power.csv", index=False)
    print(T.round(2).to_string(index=False))
    q = T[(T.clocks_corr == "read") & (T.link == .55)].set_index(["set", "truth"])
    gate = {}
    for x in ("trials", "known", "both"):
        k = [q.loc[(x, t)] for t in ("all own", "all other", "half and half")]
        gate[x] = dict(bias=max(abs(r["median"] - r["truth_diff"]) for r in k), coverage=min(r["coverage"] for r in k), power=min(k[0]["called_own"], k[1]["called_other"]))
        gate[x]["passed"] = bool(gate[x]["bias"] <= .1 and gate[x]["coverage"] >= .9 and gate[x]["power"] >= .8)
    (OUT / "gate.json").write_text(json.dumps(gate, indent=1))
    print(json.dumps(gate, indent=1))


# ---- score ------------------------------------------------------------------------------------------------------------------------


def stage_score(a):
    gate = json.loads((OUT / "gate.json").read_text())
    if not (gate["trials"]["passed"] or gate["both"]["passed"]):
        sys.exit("gate not passed: not scored")
    conf, old = trials(dropped()), known()
    for axes, no in ((10, False), (0, False), (10, True)):
        _T.extend((t | dict(set=k), axes, N_SETS, no) for k, S in (("trials", conf), ("known", old)) for t in S)
    with Pool(a.jobs) as pl:
        R = [(r | dict(set=t[0]["set"], no=t[3])) for t, r in zip(_T, pl.map(cohort, range(len(_T)), chunksize=1)) if r]
    rows = []
    for axes, no in ((10, False), (0, False), (10, True)):
        for st in ("trials", "known", "both"):
            for cl in ("both diseases", *CLASSES):
                g = [r for r in R if r["axes"] == axes and r["no"] == no and st in ("both", r["set"]) and cl in ("both diseases", r["cls"])]
                if g:
                    rows.append(dict(set=st, disease=cl, axes=axes, without_NR1D1=no, **pooled(g)))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "a605.csv", index=False)
    pd.DataFrame([dict(set=r["set"], axes=r["axes"], without_NR1D1=r["no"], name=r["name"], **pooled([r])) for r in R]).to_csv(OUT / "a605_cohorts.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 60)
    print(T.round(3).T.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("duplicates", "power", "score"))
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(exist_ok=True)
    A._P.update(A.programmes())
    globals()["stage_" + a.stage](a)
