"""A619 (registered in paper/docs/registered_experiments.md): how much of the daily rhythm does each disease leave? The cohorts of A618, read more sharply.

Size of the rhythm that clock genes and outputs share: sqrt(P case / P control), P = Re E[y x*] (x: clock state, 14 genes; y: score of the outputs, weights
learned in healthy organs, `common/learned_outputs.py`). Model: `kept.py`.

    python a619.py terms --jobs 6      # ../output/terms.pkl: per-sample terms of every cohort; prints no case / control value
    python a619.py power --jobs 6      # known truth: ../output/{power,expected}.csv, gate.json (factor that widens the limits)
    python a619.py known --jobs 6      # real loss, slow against sudden deaths (GTEx): ../output/{known,known_draws}.csv
    python a619.py organs --jobs 6     # conditions in organs after death: ../output/organs.pkl; prints no value
    python a619.py score               # ../output/{tests,diseases,systems,cohorts,table}.csv
Controlled access (GTEx history, ages, matched sets): memory only, aggregates written."""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
EXP, PAPER = HERE.parents[2], HERE.parents[3]
sys.path.insert(0, str(PAPER))
import numba  # noqa: E402, F401  (before A597's coverage.py is on the path: it hides the module numba looks for)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import learned_outputs as O  # noqa: E402

sys.path[:0] = [str(HERE.parent), str(EXP / "A618_room_for_repair/scripts")]
import a618 as M  # noqa: E402
import coverage as V  # noqa: E402
import kept as K  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, AXES, N_SETS, N_BOOT, N_PERM, N_STRUCT = 619, 10, 2000, 1000, 10000, 500      # N_STRUCT: matched sets behind the error that disease itself adds
LITTLE, KNOWN = np.log(.80), np.log(.70)                                # margins: A618's, and the least that a known disturbance takes (slow death 0.69)
MEASURES = {"rhythm": "size of the shared rhythm", "clock": "clock genes alone"}
PRESENT = False
_T: list = []
_D: dict = {}
log = M.log


# ---- per-sample terms --------------------------------------------------------------------------------------------------------------


def sample_terms(X: C.Expression, labels, n_sets, seed, without=None, fold=None, keep=False) -> dict | None:
    """Per sample: p = Re y x*, q = clock's own variance over matched sets, x2, y2; pm: p with matched gene sets in place of the clock.
    without / fold: for donors of GTEx, the persons of every fold and the fold of each sample (weights learned without the fold). keep: the states too."""
    clock = C.restrict(C.CLOCK, X.level.index)
    if len(clock.genes) < M.A.MIN_CLOCK:
        return None
    lab = pd.factorize(labels)[0]
    size = np.bincount(lab)[lab]
    fix = size / np.maximum(size - 1, 1)                                 # variances centred within a small group read low
    U = M.axes_of(X, min(AXES, len(lab) // 8), labels, clock.genes)
    x, q = M.set_terms(X, clock, labels, U)
    T = O.training()
    g = X.y.columns[X.y.columns.isin(T.genes)]
    Y = C._centre(X.y[g].to_numpy(float), labels)
    Y -= U @ (U.T @ Y)
    g, Y = g[Y.std(0) > 1e-6], Y[:, Y.std(0) > 1e-6]
    y = np.zeros(len(Y), complex)
    for f in [None] if fold is None else np.unique(fold):
        genes, W = T.weights(g, () if f is None else without[f])
        s = O.score(Y[:, g.get_indexer(genes)], W)
        if PRESENT:                                                       # sensitivity only: the reading of A582 / A618
            s = M.set_terms(X, C.restrict(M.A._P["shared"], X.level.index), labels, U)[0]
        k = slice(None) if f is None else fold == f
        y[k] = s[k]
    sets = [M.set_terms(X, s, labels, U) for s in C.matched_programmes(X, clock, n_sets, [*seed, 1])]
    m = np.mean([s[1] for s in sets], 0)
    xm = np.array([s[0] for s in sets]).T
    return dict(p=(y * np.conj(x)).real * fix, q=(q - m) * fix, x2=np.abs(x) ** 2 * fix, y2=np.abs(y) ** 2 * fix, pm=((y[:, None] * np.conj(xm)).real * fix[:, None]).astype(np.float32),
                genes=len(g), angle=np.vdot(x, y), rel=float(max(np.mean(q - m), 0) / np.mean(np.abs(x) ** 2)), **(dict(x=x, y=y, xm=xm) if keep else {}))


def cohort(i):
    c = _T[i]
    limit_threads(2)
    warnings.filterwarnings("ignore")
    X, case, st, unit, w = M.load_contrast(c)
    r = sample_terms(X, np.array([f"{a}|{s}" for a, s in zip(case, st)]), N_SETS, (SEED, i))
    log(c["name"], "read" if r else "too few clock genes")
    return r and dict(r, name=c["name"], cls=c["cls"], design=c["design"], source=c["source"], bundle=c["bundle"], gtex=c["gtex"], case=case, st=st, unit=unit, w=w, i=i)


def stage_terms(a):
    O.training()                                                          # shared with the workers (forked)
    _T[:] = M.contrasts()
    with Pool(a.jobs) as p:
        R = [r for r in p.map(cohort, range(len(_T)), chunksize=1) if r]
    pickle.dump(R, open(OUT / "terms.pkl", "wb"))
    log(len(R), "contrasts read,", sum(r["source"] == "same" for r in R), "in the main pool")


# ---- cohorts, diseases, likelihoods --------------------------------------------------------------------------------------------------


def disease_of(R) -> list[str]:
    """Class of A597 / A618 of every cohort; those outside its table count as a disease of their own."""
    out = {}
    for _, *classes in V.GROUP:
        for label, cls, pat in classes:
            for r in M.of_class(R, cls, pat):
                out.setdefault(r["name"], label)
    return [out.get(r["name"], r["cls"]) for r in R]


SYSTEM = {label: organ for organ, *classes in V.GROUP for label, *_ in classes}


def main_pool(R):
    return [r for r in R if r["source"] == "same"]


def moments(r, case, boot, measure, p=None, q=None, x2=None, y2=None):
    w = np.array([case, ~case], float) * r["w"]
    cross = measure == "rhythm"
    x2 = r["x2"] if x2 is None else x2
    return K.cohort((r["p"] if p is None else p) if cross else (r["q"] if q is None else q), w, boot, r["design"] == "pairs", cross, x2, (r["y2"] if y2 is None else y2) if cross else None, r["pm"][:, :N_STRUCT].astype(float) if cross else None)


def weight(r):
    """Weight of a cohort in the simple statistic behind the p values: harmonic effective size over the pooled size of its states (as A618)."""
    a = np.array([r["case"], ~r["case"]], float) * r["w"]
    n = a.sum(1) ** 2 / (a**2).sum(1)
    return 1 / (1 / n).sum() / np.sqrt(r["x2"].mean() * r["y2"].mean())


def p_values(Q, rng_key, n=N_PERM) -> dict:
    """One-sided p of a smaller rhythm: labels exchanged within strata or pairs; matched gene sets in place of the clock (change of P)."""
    obs, null, comp = np.zeros(2), np.zeros((2, n)), np.zeros((2, N_SETS))
    for r in Q:
        h, w = weight(r), r["w"]
        P = M.resample(r["case"], r["st"], r["unit"], np.random.default_rng([SEED, 50, *rng_key, r["i"]]), n)[1]
        for a, (o, e) in enumerate(((r["case"], P), (~r["case"], ~P))):
            v, u = o * w, e * w
            obs[a] += h * (v @ r["p"]) / v.sum()
            null[a] += h * (u @ r["p"]) / u.sum(1)
            comp[a] += h * (v @ r["pm"]) / v.sum()
    size = lambda v: M.log_strength(v[0], v[1])                          # noqa: E731
    p_l = float((1 + np.sum(size(null) <= size(obs))) / (1 + n))
    p_m = float((1 + np.sum(comp[0] - comp[1] <= obs[0] - obs[1])) / (1 + N_SETS))
    return dict(p_labels=p_l, p_matched=p_m, p=max(p_l, p_m))


# ---- known truth ---------------------------------------------------------------------------------------------------------------------


def run(seed):
    """Exchanged labels in the real cohorts; every disease loses 0, 20 or 40 % of its rhythm, cohorts differ by 0.08. Nothing real is read."""
    limit_threads(1)
    R, group = _D["R"], _D["group"]
    rng = np.random.default_rng([SEED, 10, seed])
    names = list(dict.fromkeys(group))
    truth = {d: rng.choice([1, .8, .6], p=(.6, .2, .2)) for d in names}
    out = []
    lik = {m: [] for m in MEASURES}
    for r, d in zip(R, group):
        case = M.resample(r["case"], r["st"], r["unit"], rng, 1)[1][0]
        B = M.resample(case, r["st"], r["unit"], rng, 300)[0]
        lost = 1 - (truth[d] * np.exp(rng.normal(0, .08))) ** 2
        share = np.where(case, lost, 0) * r["x2"] / r["x2"].mean()        # every case gives up its share of the rhythm, the noise stays
        P, S = max(np.average(r["p"], weights=r["w"]), 0), max(np.average(r["q"], weights=r["w"]), 0)
        z = dict(p=r["p"] - share * P, q=r["q"] - share * S, x2=r["x2"] - share * S, y2=r["y2"] - share * min(P * P / max(S, 1e-9), .9 * r["y2"].mean()))
        for m in MEASURES:
            lik[m].append(K.likelihood(**moments(r, case, B, m, **z)))
    for m in MEASURES:
        _, own, drawn, h = K.fit(np.array(lik[m]), group)
        for d, o, w in zip(names, own, drawn):
            out.append(dict(seed=seed, disease=d, measure=m, truth=truth[d], cohorts=group.count(d), own=o.astype(np.float32), drawn=K.drawn_limits(w), mean=h["mean"], mean_lower=h["mean_lower"], mean_upper=h["mean_upper"], tau=h["tau"]))
    return out


def stage_power(a):
    R = main_pool(pickle.load(open(OUT / "terms.pkl", "rb")))
    _D.update(R=R, group=disease_of(R))
    with Pool(a.jobs) as p:
        X = pd.DataFrame([r for x in p.map(run, range(a.runs), chunksize=4) for r in x])
    t = np.log(X.truth.to_numpy())
    gate, rows = {}, []
    for m in MEASURES:
        k = (X.measure == m).to_numpy()
        for f in np.arange(1, 1.61, .02):                                 # smallest factor that makes the limits valid
            L = np.array([K.own_limits(p, f) for p in X.own[k]])
            little, loss = np.mean(L[t[k] == np.log(.8), 1] > LITTLE), np.mean(L[t[k] == 0, 2] < 0)
            if max(little, loss) <= .05:
                break
        gate[m] = dict(widen=round(float(f), 2), valid=bool(max(little, loss) <= .05))
        for kind, L in (("own data", L), ("with the other diseases", np.array(list(X.drawn[k])))):
            for sel, name in ((X.cohorts[k] > 0, "all classes"), (X.cohorts[k] >= 5, "5 cohorts or more"), (X.cohorts[k] < 5, "1 to 4 cohorts")):
                for v in (1, .8, .6):
                    j = sel.to_numpy() & (X.truth[k] == v).to_numpy()
                    rows.append(dict(measure=MEASURES[m], reading=kind, classes=name, truth=v, runs=int(j.sum()), read=np.exp(np.median(L[j, 0])), error=np.median(np.abs(L[j, 0] - np.log(v))) / .6745, lower_holds=np.mean(L[j, 1] <= np.log(v) + .011), upper_holds=np.mean(L[j, 2] >= np.log(v) - .011),
                                     little=np.mean(L[j, 1] > LITTLE), below_known=np.mean(L[j, 1] > KNOWN), loss=np.mean(L[j, 2] < 0), to_restore=np.mean((L[j, 2] < 0) & (L[j, 0] < LITTLE))))
        if m == "rhythm":
            own = np.array([K.own_limits(p, f) for p in X.own[k]])
            E = X[k].assign(little=own[:, 1] > LITTLE, below_known=own[:, 1] > KNOWN, half=(own[:, 2] - own[:, 1]) / 2 / K.Z95)
            n = {d: (sum(int(r["case"].sum()) for r, g in zip(R, _D["group"]) if g == d), sum(int((~r["case"]).sum()) for r, g in zip(R, _D["group"]) if g == d)) for d in set(_D["group"])}
            G = E[E.truth == 1].groupby("disease").agg(cohorts=("cohorts", "first"), sd=("half", "median"), little=("little", "mean"), below_known=("below_known", "mean")).reset_index()
            G["cases"], G["controls"] = [n[d][0] for d in G.disease], [n[d][1] for d in G.disease]
            G.sort_values("little", ascending=False).to_csv(OUT / "expected.csv", index=False)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "power.csv", index=False)
    json.dump(gate, open(OUT / "gate.json", "w"), indent=1)
    pd.set_option("display.width", 230, "display.max_columns", 30, "display.max_rows", 100)
    print(T.round(3).to_string(index=False), "\n", json.dumps(gate), "\nclasses expected to be decided if nothing has changed:", round(G.little.sum(), 1), "little to restore;", round(G.below_known.sum(), 1), "less than a known disturbance; of", len(G))
    print(G.sort_values("little", ascending=False).round(2).to_string(index=False))


# ---- real loss: slow against sudden deaths -------------------------------------------------------------------------------------------


def folds(donors, seed=0, n=5):
    """Fold of every GTEx donor and the persons of each fold: nobody is read with weights learned from themselves."""
    ids = np.unique(np.concatenate([O.training().person, np.asarray(donors, str)]))
    f = dict(zip(ids, np.random.default_rng([SEED, 20, seed]).permutation(len(ids)) % n))
    return f, {k: [d for d in ids if f[d] == k] for k in range(n)}


def organ(j):
    limit_threads(2)
    warnings.filterwarnings("ignore")
    t, r, don, genes, draws = _T[j]
    X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5)
    ill, D = don.slow.loc[r.index].to_numpy(bool), don.loc[r.index, ["age", "male", "ischaemic_h"]].reset_index(drop=True)
    X.y = X.y.reset_index(drop=True)
    fold = np.array([_D["fold"][str(d)] for d in r.index])
    out = []
    for d in range(draws + 1):
        g = np.random.default_rng([SEED, 21, j, d])
        k = np.arange(len(ill)) if d == 0 else np.sort(np.r_[g.choice(np.flatnonzero(ill), 32, replace=False), g.choice(np.flatnonzero(~ill), 20, replace=False)])
        c = ill[k]
        s = sample_terms(X.rows(k).adjusted(D.loc[k]), c.astype(str), 100, (SEED, 22, j, d), _D["without"], fold[k])
        w = M.overlap_weights(D.loc[k, ["age", "male"]], c)
        B = M.resample(c, np.zeros(len(c), int), None, g, N_BOOT)[0]
        out.append({m: K.likelihood(**moments(dict(s, w=w, design="groups"), c, B, m)) for m in MEASURES})
    log(t, "read")
    return dict(tissue=t, draws=out)


def stage_known(a):
    from common import gtex
    gate = json.load(open(OUT / "gate.json"))
    rows, single = [], []
    for name, ill, draws in (("slow against sudden deaths", (3, 4), a.draws), ("intensive care against sudden deaths", (0,), 0)):
        pb, don = gtex.load(tissues=M.ORGANS, hardy=(1, 2, *ill), genes="all", require_tod=False)
        don["slow"] = don.hardy.isin(ill)
        cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
        genes = list(cols[~cols.duplicated(keep=False)])
        _T[:] = [(t, g.set_index("donor"), don, genes, draws) for t, g in pb.groupby("compartment") if min(don.slow.loc[g.donor].sum(), (~don.slow.loc[g.donor]).sum()) >= 35]
        del pb
        _D["fold"], _D["without"] = folds(don.index)
        with Pool(a.jobs) as p:
            R = p.map(organ, range(len(_T)), chunksize=1)
        for m in MEASURES:
            for d in range(draws + 1):
                e, lo, hi = K.own_limits(np.exp((lambda v: v - v.max())(sum(K.spread_out(r["draws"][d][m], .09) for r in R))), gate[m]["widen"])
                rows.append(dict(contrast=name, measure=MEASURES[m], draw=d, organs=len(R), size=np.exp(e), lower=np.exp(lo), upper=np.exp(hi)))
            single += [dict(contrast=name, measure=MEASURES[m], organ=r["tissue"], draw=d, **dict(zip(("size", "lower", "upper"), np.exp(K.own_limits(np.exp((lambda v: v - v.max())(K.spread_out(r["draws"][d][m], .09))), gate[m]["widen"]))))) for r in R for d in range(draws + 1)]
    one = pd.DataFrame(single)                                            # one organ = one cohort of independent persons; the pool over organs shares donors
    one[one.draw > 0].groupby(["contrast", "measure", "organ"]).agg(size=("size", "median"), found=("upper", lambda v: np.mean(v < 1)), wrongly_little=("lower", lambda v: np.mean(v > .8))).reset_index().to_csv(OUT / "known_one_organ.csv", index=False)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "known_draws.csv", index=False)
    S = T[T.draw == 0].drop(columns="draw").merge(T[T.draw > 0].groupby(["contrast", "measure"]).agg(draws=("draw", "size"), median=("size", "median"), found=("upper", lambda v: np.mean(v < 1)), wrongly_little=("lower", lambda v: np.mean(v > .8))).reset_index(), how="left", on=["contrast", "measure"])
    S.to_csv(OUT / "known.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(S.round(3).to_string(index=False))
    print(one[one.draw > 0].groupby(["contrast", "measure"]).agg(size=("size", "median"), found=("upper", lambda v: np.mean(v < 1)), wrongly_little=("lower", lambda v: np.mean(v > .8))).round(3).to_string())


# ---- conditions in organs after death --------------------------------------------------------------------------------------------------

CONDITIONS = {"t2d": "type 2 diabetes", "obese": "obesity, insulin resistance", "htn": "hypertension", "ihd": "ischaemic heart disease", "copd": "COPD", "smoking": "smoking", "depression": "depression (organs)"}


def within(v, z, a, b):
    """Mean of z = Re a b* under the weights v (draws x samples), both states centred within the arm."""
    s = np.maximum(v.sum(-1), 1e-9)
    ma, mb = ((v @ k) / (s if k.ndim == 1 else s[..., None]) for k in (a, b))
    out = (v @ z) / (s if z.ndim == 1 else s[..., None]) - (ma[..., None] * np.conj(mb) if mb.ndim > ma.ndim else ma * np.conj(mb)).real
    n = s**2 / np.maximum((v**2).sum(-1), 1e-9)
    f = n / np.maximum(n - 1, 1)                                          # a group's own mean takes one person
    return out * (f if out.ndim == f.ndim else f[..., None])


def tissue(t):
    limit_threads(2)
    warnings.filterwarnings("ignore")
    X = _D["X"][t]
    donors = [str(d) for d in X.y.index]
    X.y = X.y.reset_index(drop=True)
    r = sample_terms(X, np.zeros(len(donors), int).astype(str), 200, (SEED, 30, _D["order"].index(t)), _D["without"], np.array([_D["fold"][d] for d in donors]), keep=True)
    log(t, "read")
    return r and dict(r, tissue=t, donors=donors)


def stage_organs(a):
    """Sudden deaths, organs outside brain, blood and testis, controls matched to every case as in A584 (sex, manner of death, age, ischaemic time);
    persons drawn again across all their organs."""
    sys.path[:0] = [str(EXP / "A584_conditions_link/scripts")]
    import a584 as E
    from common import gtex
    cohorts = E.ML.load_cohorts()
    ph = gtex.phenotypes(sorted(set(E.HISTORY.values()))).apply(pd.to_numeric, errors="coerce")
    pb, q, _ = cohorts["fast"]
    q = q.drop(columns=[c for c in E.HISTORY if c in q])
    for c, col in E.HISTORY.items():
        q[c] = ph[col].where(ph[col].isin([0, 1])).reindex(q.index)
    plans = {c: E.ML.make_plan(E.design(c), q, pb, "fast")[0] for c in CONDITIONS}
    tissues = sorted({t for p in plans.values() for t in p if not t.startswith(("Brain", "Whole Blood", "Testis"))})
    pb, don = gtex.load(tissues=tissues, hardy=E.ML.COH["fast"], genes="all", depth="library_size", require_tod=True)
    cols = pd.Index([g for g in pb.columns if g not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    _D["X"] = {t: C.Expression.from_counts(r.set_index("donor")[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.donor, ["age", "male", "ischaemic_h"]]) for t, r in pb.groupby("compartment")}
    del pb
    _D["order"] = sorted(_D["X"])
    _D["fold"], _D["without"] = folds(sorted({str(d) for X in _D["X"].values() for d in X.y.index}))
    with Pool(a.jobs) as p:
        R = {r["tissue"]: r for r in p.map(tissue, _D["order"], chunksize=1) if r}
    ids = sorted({d for r in R.values() for d in r["donors"]})
    draw = np.random.default_rng([SEED, 31]).poisson(1.0, (N_BOOT, len(ids))).astype(float)
    swap = np.random.default_rng([SEED, 32]).random((2000, len(ids)))
    out = {}
    for c, label in CONDITIONS.items():
        S = {m: dict(obs=np.zeros(2), boot=np.zeros((2, N_BOOT)), null=np.zeros((2, 2000))) for m in MEASURES}
        structure = 0.0
        cases, controls, used_t = set(), set(), 0
        for t, sets in plans[c].items():
            r = R.get(t)
            if r is None:
                continue
            at = {d: i for i, d in enumerate(r["donors"])}
            rows = [[at[str(d)] for d in s if str(d) in at] for s in sets if str(s[0]) in at]
            rows = [s for s in rows if len(s) >= 2]
            if len(rows) < 10:
                continue
            used_t += 1
            person = np.array([ids.index(d) for d in r["donors"]])
            w = np.zeros((2, len(at)))
            for s in rows:                                                # every matched set counts once in each arm
                w[0, s[0]] += 1
                w[1, s[1:]] += 1 / (len(s) - 1)
                cases.add(r["donors"][s[0]])
                controls |= {r["donors"][i] for i in s[1:]}
            pad = np.full((len(rows), max(map(len, rows))), -1)
            for i, s in enumerate(rows):
                pad[i, :len(s)] = s
            pick = np.where(pad[None] >= 0, swap[:, person[pad]], -1).argmax(2)        # label exchanged within matched sets, the same number per person everywhere
            z = np.zeros((2, 2000, len(at)))
            take = pad[np.arange(len(rows))[None], pick]
            for i, s in enumerate(rows):
                z[1][:, s] += 1 / (len(s) - 1)
            np.add.at(z[0], (np.arange(2000)[:, None], take), 1)
            np.subtract.at(z[1], (np.arange(2000)[:, None], take), 1 / (np.array([len(s) for s in rows]) - 1)[None])
            b, x, y = draw[:, person], r["x"], r["y"]
            for m in MEASURES:
                h = len(rows) / (np.sqrt(r["x2"].mean() * r["y2"].mean()) if m == "rhythm" else r["x2"].mean())
                f = (lambda v: within(v, r["p"], y, x)) if m == "rhythm" else (lambda v: within(v, r["q"], x, x) + np.mean(np.abs(v @ r["xm"] / np.maximum(v.sum(-1), 1e-9)[..., None]) ** 2, -1))
                for arm in (0, 1):
                    S[m]["obs"][arm] += h * f(w[arm])
                    S[m]["boot"][arm] += h * f(b * w[arm])
                    S[m]["null"][arm] += h * f(z[arm])
                if m == "rhythm":                                         # change of matched sets beyond sampling, as in the cohorts
                    g = lambda v: within(v, r["pm"].astype(float), y, r["xm"])      # noqa: E731
                    structure += h**2 * max(np.mean((g(w[0]) - g(w[1])) ** 2) - np.var(g(b * w[0]) - g(b * w[1]), 0).mean(), 0)
        out[label] = {m: dict(log=float(M.log_strength(*s["obs"])), sd=float(M.spread(M.log_strength(*s["boot"]))), null_sd=float(M.spread(M.log_strength(*s["null"]))), p_labels=float((1 + np.sum(M.log_strength(*s["null"]) <= M.log_strength(*s["obs"]))) / 2001)) for m, s in S.items()} | dict(tissues=used_t, cases=len(cases), controls=len(controls), structure_sd=float(np.sqrt(structure) / 2 / S["rhythm"]["boot"].mean()))
    pickle.dump(out, open(OUT / "organs.pkl", "wb"))
    print(pd.DataFrame([dict(condition=k, tissues=v["tissues"], cases=v["cases"], controls=v["controls"], sd_rhythm=max(v["rhythm"]["sd"], v["rhythm"]["null_sd"]), sd_clock=max(v["clock"]["sd"], v["clock"]["null_sd"]), sd_structure=v["structure_sd"]) for k, v in out.items()]).round(3).to_string(index=False))      # errors only


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("terms", "power", "known", "organs", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=200)
    ap.add_argument("--draws", type=int, default=40)
    ap.add_argument("--exchanged", type=int, help="score: test the code on exchanged labels (seed)")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(4)
    if a.stage == "score":
        import score619
        score619.main(a.exchanged)
    else:
        dict(terms=stage_terms, power=stage_power, known=stage_known, organs=stage_organs)[a.stage](a)
