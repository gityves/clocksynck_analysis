"""A618 (registered in paper/docs/registered_experiments.md): how much clock is there to restore in each disease?

Strength of the clock in disease / control: square root of the ratio of S, the variance between persons that the clock genes share.

    python a618.py terms --jobs 6    # ../output/terms.pkl: S per arm (clock, control gene sets, planted clocks); prints no case / control value
    python a618.py power             # known truth, picks the primary reading: ../output/{planted,precision}.csv, primary.json
    python a618.py gtex --jobs 6     # known loss, slow against sudden deaths: ../output/{gtex,gtex_draws}.csv
    python a618.py gtex --jobs 6 --group icu --draws 0    # yardstick: intensive care against sudden deaths, ../output/gtex_icu.csv
    python a618.py score             # ../output/first_scoring/{tests,classes,cohorts}.csv
    python a618.py terms --fine --jobs 6 && python a618.py score --fine    # deviation after scoring: 2,000 control sets, 10,000 exchanges of labels -> ../output/{tests,classes,cohorts,between}.csv
"""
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
sys.path[:0] = [str(EXP / d / "scripts") for d in ("A582_disease_outputs", "A589_alzheimer_clock", "A597_own_outputs")] + [str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a582 as A  # noqa: E402
import contrasts as K  # noqa: E402
from a589 import overlap_weights  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync._core.controls import responsive_pseudo_genes  # noqa: E402
from clocksync._core.responsive_broad import RESPONSIVE_BROAD  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N, RUNS = 618, 200, 1000, 40
STRENGTHS = (1.0, 0.9, 0.8, 0.6)                                   # planted, cases over controls
READINGS = {"as measured": (0, False), "as measured, excess": (0, True), "mix removed": (10, False), "mix removed, excess": (10, True)}
MARGIN, Z95, MIN_COHORTS = 0.80, 1.645, 5
ORGANS = ["Skin - Not Sun Exposed (Suprapubic)", "Lung", "Heart - Left Ventricle", "Heart - Atrial Appendage", "Liver", "Colon - Transverse", "Colon - Sigmoid", "Esophagus - Mucosa", "Muscle - Skeletal",
          "Adipose - Subcutaneous", "Adipose - Visceral (Omentum)", "Artery - Tibial", "Artery - Aorta", "Stomach", "Thyroid"]
_T: list = []
_FINE: dict = {}


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- S per arm -------------------------------------------------------------------------------------------------------------------


def axes_of(X: C.Expression, k: int, labels, exclude) -> np.ndarray:
    """The k main axes of the samples (as `Expression.without_axes`), samples x k."""
    if k == 0:
        return np.zeros((len(X.y), 0))
    y = C._centre(X.y.to_numpy(float), labels)
    use = ~np.isin(X.y.columns, list(C.EXCLUDED | set(exclude)))
    return np.linalg.svd(y[:, use], full_matrices=False)[0][:, :k]


def set_terms(X: C.Expression, w: Waveform, labels, U, extra=None):
    """(state, S term) per sample of one gene set, axes U removed; `extra` (samples x genes) is added to the expression before."""
    genes = list(w.genes)
    y = C._centre(X.y[genes].to_numpy(float) + (0 if extra is None else extra), labels)
    y = y - U @ (U.T @ y)
    c = None if X.counts is None else pd.Series(X.counts[genes].to_numpy(float), index=genes)
    return C._set_terms(C.Expression(pd.DataFrame(y, columns=genes), X.level, c), w, labels)


def resample(case, strata, unit, rng, n=N):
    """(persons drawn again within arm and stratum, exchanged labels), n x samples. `unit`: person of each sample, for pairs."""
    P = np.tile(case, (n, 1))
    if unit is not None:
        m = unit.max() + 1
        return rng.multinomial(m, np.ones(m) / m, size=n)[:, unit].astype(float), P ^ (rng.random((n, m)) < .5)[:, unit]
    W = np.zeros((n, len(case)))
    for v in np.unique(strata):
        k = np.flatnonzero(strata == v)
        P[:, k] = rng.permuted(P[:, k], axis=1)
        for a in (True, False):
            j = k[case[k] == a]
            W[:, j] = rng.multinomial(len(j), np.ones(len(j)) / len(j), size=n)
    return W, P


def read(X: C.Expression, case, strata, unit, w, seed, planted=True, n_sets=N_SETS, n=N) -> dict | None:
    """S of the clock, of the control sets and of planted clocks per arm (0: cases), for both numbers of axes."""
    clock = C.restrict(C.CLOCK, X.level.index)
    if len(clock.genes) < A.MIN_CLOCK:
        return None
    labels = np.array([f"{a}|{s}" for a, s in zip(case, strata)])
    lab = pd.factorize(labels)[0]
    size = np.bincount(lab)[lab]
    fix = (size / (size - 1))[:, None]                             # variances centred within a small group read low
    matched = C.matched_programmes(X, clock, n_sets, [*seed, 1])
    resp = [Waveform(tuple(s), clock.amp, clock.psi) for s in responsive_pseudo_genes(X.level, n_sets, np.random.default_rng([*seed, 2]), genes=clock.genes, responsive=RESPONSIVE_BROAD)]
    rng = np.random.default_rng([*seed, 3])
    W, P = resample(case, strata, unit, rng, n)
    arms = np.array([case, ~case], float) * w
    out = {}
    for k in (0, 10):
        U = axes_of(X, min(k, len(case) // 8), labels, clock.genes)
        T = [set_terms(X, s, labels, U) for s in (clock, *matched, *resp)]
        q = np.array([t[1] for t in T]).T * fix
        means = np.c_[q[:, 0], q[:, 1:1 + n_sets].mean(1), q[:, 1 + n_sets:].mean(1)]
        avg = lambda V, Q: V @ Q / V.sum(1, keepdims=True)         # noqa: E731
        r = dict(obs=avg(arms, q), scale=float((avg(arms, np.abs(T[0][0][:, None]) ** 2 * fix)).mean()), rel=avg(arms, q[:, :1])[:, 0] / avg(arms, np.abs(T[0][0][:, None]) ** 2 * fix)[:, 0],
                 boot=np.array([avg(a * W, means) for a in arms]), null=np.array([avg(v * w, means) for v in (P, ~P)]))
        if planted:
            size_x = np.sqrt(max(out.get(0, r)["obs"][:, 0].mean(), 0) / 2)       # a clock as strong as the cohort's (both arms together)
            sets, B = C.matched_programmes(X, clock, RUNS, [*seed, 4]), W[:300]
            g = np.random.default_rng([*seed, 5])
            x = g.normal(size=(RUNS, len(case), 2)) * size_x
            if unit is not None:                                   # two samples of a person share its hour
                x = x[:, unit]
            V = np.array([[set_terms(X, s, labels, U, extra=np.where(case, a, 1.0)[:, None] * (x[j] @ (s.X - s.X.mean(0)).T))[1] for a in STRENGTHS] for j, s in enumerate(sets)])
            V = (V * fix[:, 0]).reshape(-1, len(case)).T
            r["planted"] = avg(arms, V).reshape(2, RUNS, -1)
            r["planted_boot"] = np.array([avg(a * B, V) for a in arms]).reshape(2, len(B), RUNS, -1)
        out[k] = r
    e = [arms[a].sum() ** 2 / (arms[a] ** 2).sum() for a in (0, 1)]
    return dict(reads=out, eff=e, h=1 / (1 / e[0] + 1 / e[1]), n_case=int(case.sum()), n_control=int((~case).sum()))


def load_contrast(c):
    """(expression without age and sex, case, strata, person of each sample if paired, weights that balance the arms)."""
    m, case, strata = K.select(pd.read_csv(ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)
    st = np.zeros(len(case), int) if strata is None else pd.factorize(strata)[0]
    D = A.covariates(m)
    X = A.expression(c["bundle"], m["sample"]).adjusted(D)
    pairs = c["design"] == "pairs"
    w = np.ones(len(case)) if pairs else overlap_weights(pd.concat([D, pd.get_dummies(pd.Series(st, index=m.index, name="s").astype(str), drop_first=True).astype(float)], axis=1), case)
    return X, case, st, pd.factorize(m.person)[0] if pairs else None, w


def cohort(i):
    c = _T[i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    r = read(*load_contrast(c), (SEED, i), **_FINE)
    log(c["name"], "read" if r else "too few clock genes")
    return r and dict(r, name=c["name"], cls=c["cls"], design=c["design"], source=c["source"], bundle=c["bundle"])


# ---- pooling ---------------------------------------------------------------------------------------------------------------------


def sums(Q, reading, key, family=1):
    """Sum over cohorts of S per arm on the reading's scale. key: obs | null | boot | planted | planted_boot. Shape: cohorts x arms x ..."""
    k, excess = READINGS[reading]
    out = []
    for r in Q:
        d = r["reads"][k]
        n_sets = (d["obs"].shape[1] - 1) // 2
        if key == "obs":
            v = d["obs"][:, 0] - (d["obs"][:, 1:1 + n_sets].mean(1) if family == 1 else d["obs"][:, 1 + n_sets:].mean(1)) * excess
        elif key in ("boot", "null"):
            v = d[key][..., 0] - d[key][..., family] * excess
        elif key == "planted":
            v = d[key] - d["obs"][:, 1:1 + n_sets].mean(1)[:, None, None] * excess
        else:
            v = d[key] - d["boot"][:, :d[key].shape[1], 1][:, :, None, None] * excess
        out.append(v * r["h"] / d["scale"])
    return np.array(out)


def log_strength(a, b):
    """Log of the strength ratio; 0.05 is the floor (no clock left)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > 0, np.log(np.maximum(np.sqrt(np.maximum(a, 0) / b), 0.05)), np.nan)


def spread(v, axis=0):
    lo, hi = np.nanquantile(v, [.16, .84], axis=axis)
    return (hi - lo) / 2


def pooled(Q, reading, rng, obs="obs", boot="boot", family=1) -> dict:
    """Strength case / control over the cohorts Q with its limits (one-sided 95 %), arrays over planted runs if there are any."""
    s, b = sums(Q, reading, obs, family), sums(Q, reading, boot, family)
    est = log_strength(s[:, 0].sum(0), s[:, 1].sum(0))
    sd = spread(log_strength(b[:, 0].sum(0), b[:, 1].sum(0)))
    if len(Q) >= MIN_COHORTS:                                      # cohorts drawn again as well: does it hold for other cohorts?
        n = b.shape[2]
        M = rng.multinomial(len(Q), np.ones(len(Q)) / len(Q), size=n).T.astype(float).reshape(len(Q), n, *[1] * (b.ndim - 3))
        sd = np.maximum(sd, spread(log_strength((b[:, 0] * M).sum(0), (b[:, 1] * M).sum(0))))
    return dict(log=est, sd=sd, strength=np.exp(est), lower=np.exp(est - Z95 * sd), upper=np.exp(est + Z95 * sd))


def usable(R):
    return [r for r in R if r and all(np.isfinite(r["reads"][k]["scale"]) and r["reads"][k]["scale"] > 0 for k in (0, 10))]


def main_pool(R):
    return [r for r in usable(R) if r["source"] == "same"]


# ---- stages ----------------------------------------------------------------------------------------------------------------------


def contrasts():
    new = K.new_cohorts(ROOT, shared=EXP / "A597_own_outputs/output/shared_samples.csv")
    return [c for s in ("first", "second", "third", "fibrosis") for c in A.SETS[s][0] if c["pool"]] + [c for c in new if c["pool"]]


def stage_terms(a):
    if a.fine:
        _FINE.update(planted=False, n_sets=2000, n=10000)
    _T[:] = contrasts()
    log(len(_T), "contrasts")
    with Pool(a.jobs) as p:
        R = [r for r in p.map(cohort, range(len(_T)), chunksize=1) if r]
    pickle.dump(R, open(OUT / ("terms_fine.pkl" if a.fine else "terms.pkl"), "wb"))
    log(len(R), "read,", len(main_pool(R)), "in the main pool")


def stage_power(a):
    """No observed case / control value is computed here: planted clocks and exchanged labels only."""
    R = main_pool(pickle.load(open(OUT / "terms.pkl", "rb")))
    rows, rng, most = [], np.random.default_rng([SEED, 90]), int(stats.binom.ppf(.95, RUNS, .05))
    for name in READINGS:
        p = pooled(R, name, rng, "planted", "planted_boot")
        z = sums(R, name, "null")
        null = log_strength(z[:, 0].sum(0), z[:, 1].sum(0))
        for j, t in enumerate(STRENGTHS):
            rows.append(dict(reading=name, cohorts=len(R), planted=t, read=np.nanmean(p["strength"][:, j]), error=np.nanmean(p["strength"][:, j]) - t, sd_runs=np.nanstd(p["log"][:, j]), sd_stated=np.nanmedian(p["sd"][:, j]),
                             holds_truth=np.mean(np.abs(p["log"][:, j] - np.log(t)) <= Z95 * p["sd"][:, j]), little_to_restore=int(np.sum(p["lower"][:, j] > MARGIN)), loss_called=int(np.sum(p["upper"][:, j] < 1)), runs=RUNS,
                             limit_if_unchanged=np.exp(-Z95 * np.nanmedian(p["sd"][:, 0])), null_mean=np.nanmean(null), null_sd=np.nanstd(null)))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "planted.csv", index=False)
    ok = {}
    for name, g in T.groupby("reading", sort=False):
        s = g.set_index("planted")
        ok[name] = bool((s.error.abs() <= .05).all() and s.little_to_restore[.8] <= most and s.little_to_restore[.6] <= most and s.loss_called[1.0] <= most)
    good = [n for n in ok if ok[n]]
    primary = min(good, key=lambda n: T[(T.reading == n) & (T.planted == 1)].sd_stated.iloc[0]) if good else None
    json.dump(dict(passes=ok, primary=primary, most_false_calls=most), open(OUT / "primary.json", "w"), indent=1)
    import coverage as V
    rows = []
    for organ, *classes in V.GROUP:                                # what each class could show if nothing had changed
        for label, cls, pat in classes:
            Q = of_class(R, cls, pat)
            if Q:
                z = sums(Q, primary or "mix removed, excess", "null")
                sd = spread(log_strength(z[:, 0].sum(0), z[:, 1].sum(0)))
                rows.append(dict(organ=organ, disease=label, cohorts=len(Q), cases=sum(r["n_case"] for r in Q), controls=sum(r["n_control"] for r in Q), limit_if_unchanged=np.exp(-Z95 * sd)))
    D = pd.DataFrame(rows).sort_values("limit_if_unchanged", ascending=False)
    D.to_csv(OUT / "precision.csv", index=False)
    pd.set_option("display.width", 240, "display.max_columns", 40, "display.max_rows", 100)
    print(T.round(3).to_string(index=False), "\n", json.dumps(ok), "\nprimary:", primary, "\n", D.round(2).to_string(index=False))


def of_class(R, cls, pat):
    import re
    return [r for r in R if (r["cls"] in cls and (pat is None or re.search(pat, r["name"], re.I))) or (r["cls"] == "skin" and pat and re.search(pat, r["name"], re.I))]


def organ(j):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t, r, don, genes, draws = _T[j]
    X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5)
    case, D = don.slow.loc[r.index].to_numpy(bool), don.loc[r.index, ["age", "male", "ischaemic_h"]].reset_index(drop=True)
    X.y = X.y.reset_index(drop=True)
    out = []
    for d in range(draws + 1):                                     # 0: all donors; then draws of the size of the cohorts (median 32 and 20)
        g = np.random.default_rng([SEED, 70, j, d])
        k = np.arange(len(case)) if d == 0 else np.sort(np.r_[g.choice(np.flatnonzero(case), 32, replace=False), g.choice(np.flatnonzero(~case), 20, replace=False)])
        c, Y = case[k], X.rows(k).adjusted(D.loc[k])
        out.append(read(Y, c, np.zeros(len(k), int), None, overlap_weights(D.loc[k, ["age", "male"]], c), (SEED, 71, j, d), planted=False, n_sets=N_SETS if d == 0 else 50))
    log(t, "read")
    return dict(tissue=t, draws=out)


def stage_gtex(a):
    from common import gtex
    primary = json.load(open(OUT / "primary.json"))["primary"]
    ill = (3, 4) if a.group == "slow" else (0,)
    pb, don = gtex.load(tissues=ORGANS, hardy=(1, 2, *ill), genes="all", require_tod=False)
    don["slow"] = don.hardy.isin(ill)
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    _T[:] = [(t, g.set_index("donor"), don, genes, a.draws) for t, g in pb.groupby("compartment") if min(don.slow.loc[g.donor].sum(), (~don.slow.loc[g.donor]).sum()) >= 35]
    del pb
    with Pool(a.jobs) as p:
        R = p.map(organ, range(len(_T)), chunksize=1)
    rng, rows = np.random.default_rng([SEED, 91]), []
    for d in range(a.draws + 1):
        Q = usable([r["draws"][d] for r in R])
        for name in READINGS:
            p = pooled(Q, name, rng)
            rows.append(dict(draw=d, reading=name, organs=len(Q), **{k: float(p[k]) for k in ("strength", "lower", "upper", "sd")}))
    T = pd.DataFrame(rows)
    if not a.draws:
        T.to_csv(OUT / f"gtex_{a.group}.csv", index=False)
        return print(T.round(3).to_string(index=False))
    T.to_csv(OUT / "gtex_draws.csv", index=False)
    S = T[T.draw > 0].groupby("reading", sort=False).agg(organs=("organs", "median"), median_strength=("strength", "median"), loss_found=("upper", lambda v: np.mean(v < 1)), wrongly_little=("lower", lambda v: np.mean(v > MARGIN)))
    S = S.join(T[T.draw == 0].set_index("reading")[["strength", "lower", "upper"]].add_prefix("all_donors_")).reset_index()
    S["primary"] = S.reading == primary
    S.to_csv(OUT / "gtex.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 40)
    print(S.round(3).to_string(index=False))


def calls(Q, name, rng) -> dict:
    """Estimate, limits and one-sided p of a loss: exchanged labels, matched sets, responsive sets."""
    k, excess = READINGS[name]
    p = pooled(Q, name, rng)
    z = sums(Q, name, "null")
    null = log_strength(z[:, 0].sum(0), z[:, 1].sum(0))
    h = np.array([r["h"] / r["reads"][k]["scale"] for r in Q])
    O = np.tensordot(h, np.array([r["reads"][k]["obs"] for r in Q]), 1)                                        # arms x sets
    change, n_sets = O[0] - O[1], (O.shape[1] - 1) // 2
    comp = lambda v: float((1 + np.sum(v <= change[0])) / (1 + len(v)))                                        # noqa: E731
    return dict(cohorts=len(Q), cases=sum(r["n_case"] for r in Q), controls=sum(r["n_control"] for r in Q), strength=float(p["strength"]), lower=float(p["lower"]), upper=float(p["upper"]), sd=float(p["sd"]),
                p_labels=float((1 + np.sum(null <= p["log"])) / (1 + len(null))), p_matched=comp(change[1:1 + n_sets]), p_responsive=comp(change[1 + n_sets:]))


def stage_score(a):
    import coverage as V
    primary, out = json.load(open(OUT / "primary.json"))["primary"], OUT if a.fine else OUT / "first_scoring"
    out.mkdir(exist_ok=True)
    R = usable(pickle.load(open(OUT / ("terms_fine.pkl" if a.fine else "terms.pkl"), "rb")))
    M, rng = main_pool(R), np.random.default_rng([SEED, 92])
    skin = {"psoriasis", "psoriatic arthritis (skin)", "atopic dermatitis", *K.SKIN_NEW}
    inflamed = lambda r: r["cls"] in skin or (r["cls"] == "skin")                                              # noqa: E731
    pools = {"main pool": M, "controls from elsewhere": [r for r in R if r["source"] != "same"], "main pool, separate persons": [r for r in M if r["design"] == "groups"], "main pool, lesion against own tissue": [r for r in M if r["design"] == "pairs"],
             "main pool, without inflamed skin": [r for r in M if not inflamed(r)]}
    T = pd.DataFrame([dict(pool=n, reading=x, primary=x == primary, **calls(Q, x, rng)) for n, Q in pools.items() for x in READINGS])
    T.to_csv(out / "tests.csv", index=False)
    rows = []
    for x in READINGS:
        for where, S in (("main pool", M), ("controls from elsewhere", pools["controls from elsewhere"])):
            for organ_, *classes in V.GROUP:
                for label, cls, pat in classes:
                    Q = of_class(S, cls, pat)
                    if Q:
                        rows.append(dict(reading=x, primary=x == primary, controls_from=where, organ=organ_, disease=label, **calls(Q, x, rng)))
    D = pd.DataFrame(rows)
    D["p"] = D[["p_labels", "p_matched"]].max(axis=1)
    k = (D.reading == primary) & (D.controls_from == "main pool")
    order = D[k].sort_values("p")
    D.loc[order.index, "p_holm"] = np.minimum(np.maximum.accumulate(order.p * np.arange(len(order), 0, -1)), 1)
    D["little_to_restore"] = D.lower > MARGIN
    D.to_csv(out / "classes.csv", index=False)
    rows = []                                                      # one estimate per disease, and how far diseases differ
    for x in READINGS:
        g = D[(D.reading == x) & (D.controls_from == "main pool") & (D.sd < 0.5)]
        m, se, tau, p_het, _ = A.random_effects(np.log(g.strength.to_numpy()), g.sd.to_numpy())
        rows.append(dict(reading=x, primary=x == primary, diseases=len(g), strength=np.exp(m), lower=np.exp(m - Z95 * se), upper=np.exp(m + Z95 * se), sd_between=tau, p_het=p_het, next_disease_lower=np.exp(m - Z95 * np.hypot(se, tau)), next_disease_upper=np.exp(m + Z95 * np.hypot(se, tau))))
    B = pd.DataFrame(rows)
    B.to_csv(out / "between.csv", index=False)
    pd.DataFrame([dict(reading=x, primary=x == primary, name=r["name"], cls=r["cls"], design=r["design"], source=r["source"], clock_rel_case=r["reads"][READINGS[x][0]]["rel"][0], clock_rel_control=r["reads"][READINGS[x][0]]["rel"][1], **calls([r], x, rng))
                  for x in READINGS for r in R]).drop(columns="cohorts").to_csv(out / "cohorts.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_rows", 200)
    print(T.round(3).to_string(index=False), "\n\n", D[D.primary].drop(columns=["reading", "primary"]).round(4).to_string(index=False), "\n\n", B.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("terms", "power", "gtex", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--draws", type=int, default=100)
    ap.add_argument("--fine", action="store_true")
    ap.add_argument("--group", choices=("slow", "icu"), default="slow")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(4)
    dict(terms=stage_terms, power=stage_power, gtex=stage_gtex, score=stage_score)[a.stage](a)
