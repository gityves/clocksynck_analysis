"""A616 (registered in paper/docs/registered_experiments.md, POST HOC): is the loss of the organs' own part the clock's, condition by condition?

    python a616.py companions [--jobs 6]     # ../output/companions.csv: the programmes of A615 in psoriasis, tumours, other sets, intensive care
    python a616.py score                     # ../output/{tests,clock,skin_pairs,turned}.csv
    python a616.py levels                    # ../output/levels.csv: psoriasis, on the skin's genes whose level the plaque keeps, and on the others
Aggregates only."""
import argparse
import copy
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A615_disease_programmes/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a615 as D  # noqa: E402
import atlas as T  # noqa: E402
import contexts as X  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT, SEED = HERE.parents[1] / "output", 616
PARTS, LEAST = ("common", "own", "own_over_common"), 20
SETS = {"psoriasis": lambda h: h.cls == "psoriasis", "tumours": lambda h: h.tumour, "inflamed skin without psoriasis": lambda h: h.organ == "skin" and h.cls != "psoriasis",
        "without inflamed skin": lambda h: h.organ != "skin" and not h.tumour}
_Z = {}


def cohorts(genes, organs):
    """All cohorts of A615 and its tumours, ready for the state of any gene set."""
    out = []
    for cancer in (False, True):
        for c in D.contrasts(organs, cancer=cancer):
            h = D.cohort(c)
            if h is not None:
                h.clean(genes).tumour = cancer
                out.append(h)
    return out


def by_set(hs, E, n):
    """set -> parts in the controls, log ratios case / control and their SE (persons resampled)."""
    out = []
    for name, inside in SETS.items():
        e = [x for h, x in zip(hs, E) if inside(h)]
        if not e:
            continue
        p = D.pooled(e)
        r = D.log_ratios(p)
        out.append(dict(set=name, cohorts=len(e), **{f"control_{a}": p[1][0, j] for j, a in enumerate(PARTS[:2])}, **{f"control_{a}_se": p[1][1:n + 1, j].std() for j, a in enumerate(PARTS[:2])},
                        **{a: r[0, j] for j, a in enumerate(PARTS)}, **{f"{a}_se": r[1:n + 1, j].std() for j, a in enumerate(PARTS)}))
    return out


def in_organ(wave, seed, n):
    """Disease and tumours: yardstick and state from the gene set in the organ itself."""
    Y = D.own_yardstick(_Z["healthy"], wave, _Z["genes"], seed)
    if Y is None:
        return []
    hs, E = [], []
    for h in _Z["cohorts"]:
        if h.organ in Y.organs and len(C.restrict(wave, set(h.context.genes)).genes) >= D.MIN_CLOCK:
            c = D.read_clock(h, wave, 0.0)
            if D.readable(c, h):
                hs.append(h)
                E.append(D.terms(h, c, Y, *D.draws(h, n, [SEED, seed, len(E)])))
    return by_set(hs, E, n)


def in_intensive_care(wave, seed, n):
    """Yardstick (sudden deaths) and state (intensive care) from the gene set in the donor's other organs."""
    Y, offset = D.companion_yardstick(_Z["meta"], _Z["sudden"], wave, _Z["genes"], seed)
    if Y is None:
        return []
    W, parts = Y.weights(100, seed), 0
    for o in Y.organs:                                                                 # does the yardstick itself hold the two parts?
        R = Y.reference(o, W)[0]
        parts = parts + np.stack([T.number(R[:, k, k]).real for k in (0, 1)], 1)
    body, con = X.Body("icu", _Z["meta"], genes=wave), []
    for c in _Z["icu"]:
        if c.organ not in Y.organs:
            continue
        h, noise = body.outside(c.info["tissue"])
        at = h.index.get_indexer(c.person)
        if (at >= 0).sum() < X.MIN_N:
            continue
        k = np.flatnonzero(at >= 0)
        B, v, d = L.basis(c.basis[k]), L.two(h.to_numpy()[at[k]]), L.copy_rows(c, k)
        d.h, d.noise = [v - B @ (B.T @ v)], [np.asarray(noise, float)]
        con.append(d)
    k = T.kept(con, Y, n, [SEED, seed])
    return [dict(set="intensive care", cohorts=len(con), control_common=parts[0, 0], control_common_se=parts[1:, 0].std(), control_own=parts[0, 1], control_own_se=parts[1:, 1].std(), common=k["common"], own=k["own"], own_minus_common=k["own_minus_common"],
                 own_minus_common_se=(k["own_minus_common_hi"] - k["own_minus_common_lo"]) / 3.92)]


def companion(i, n=200):
    limit_threads(2)
    warnings.filterwarnings("ignore")
    wave = _Z["waves"][i]
    rows = in_organ(wave, i, n) + in_intensive_care(wave, i, n)
    D.log("companion", i, wave.name, len(rows), "sets")
    return [dict(companion=i, name=wave.name, **r) for r in rows]


def prepare(own=False):
    warnings.filterwarnings("ignore")
    Z = T.load(groups=("icu",), elsewhere=False, **({"second": "own"} if own else {}))
    _Z.update(meta=Z["meta"], genes=Z["genes"], offset=Z["offset"], sudden=[T.with_(t, states=t.states[:1]) for t in Z["sudden"]], healthy=D.healthy(Z["sudden"], Z["genes"]), cohorts=cohorts(Z["genes"], Z["organs"]))
    _Z["icu"] = T.contexts_of(Z["icu"], Z["genes"])
    D.log(len(_Z["cohorts"]), "cohorts,", len(_Z["icu"]), "tissues of intensive care")
    return Z


def companions(jobs):
    prepare()
    _Z["waves"] = D.companions(_Z["sudden"], _Z["genes"])
    R = []
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=6) as pool:
        for x in pool.imap_unordered(companion, range(len(_Z["waves"]))):              # saved after every companion
            R += x
            pd.DataFrame(R).to_csv(OUT / "companions.csv", index=False)


def swapped(h, c):
    """Paired cohort: every sample with the clock state of the other sample of its person (lesion with the uninvolved skin's, and the reverse)."""
    first = {(u, a): i for i, (u, a) in enumerate(zip(h.unit, h.case))}
    d = copy.copy(c)
    d.h = [c.project(c.h[0][[first[u, not a] for u, a in zip(h.unit, h.case)]])]
    return d


def score(n=2000):
    from statsmodels.stats.multitest import multipletests
    limit_threads(8)
    prepare()
    Yo, E, hs = D.own_yardstick(_Z["healthy"], C.CLOCK, _Z["genes"], 0), [], []
    for h in _Z["cohorts"]:
        c = D.read_clock(h, C.CLOCK, 0.0)
        if D.readable(c, h):
            hs.append(h)
            E.append(D.terms(h, c, Yo, *D.draws(h, n, [SEED, len(E)])))
    clock = pd.DataFrame(by_set(hs, E, n)).set_index("set")
    clock.to_csv(OUT / "clock.csv")
    D.log("clock read as its companions")
    # lesion against the clock of the same person's uninvolved skin (body's yardstick)
    Y, rows = T.yardstick(_Z["sudden"], _Z["genes"]), []
    for cls in ("psoriasis", "atopic dermatitis"):
        P = [h for h in hs if h.cls == cls and h.pairs and h.organ == "skin"]
        for what, change in (("own clock", lambda h, c: c), ("clock of the other sample of the person", swapped)):
            e = [D.terms(h, change(h, D.read_clock(h, C.CLOCK, _Z["offset"]["skin"])), Y, *(v[:, :n + 1] for v in D.draws(h, n, [SEED, 7, i]))) for i, h in enumerate(P)]
            for arm, k in zip(("lesion", "uninvolved skin"), D.pooled(e)):
                lo, hi = L.interval(k)
                rows.append(dict(disease=cls, cohorts=len(P), persons=sum(int(h.case.sum()) for h in P), outputs_of=arm, read_against=what, common=k[0, 0], common_lo=lo[0], common_hi=hi[0], own=k[0, 1], own_lo=lo[1], own_hi=hi[1]))
    # lost, or kept at another hour? both parts of the complex k: at the hour of the yardstick, and a quarter of a day later
    both = []

    def parts(k):
        """draws x (common, own), complex -> estimate and interval of the two parts."""
        out = {}
        for j, name in enumerate(PARTS[:2]):
            for what, v in (("same_hour", k[:, j].real), ("six_hours_later", k[:, j].imag)):
                lo, hi = L.interval(v)
                out |= {f"{name}_{what}": v[0], f"{name}_{what}_lo": lo, f"{name}_{what}_hi": hi}
        return out
    for name in ("psoriasis", "tumours", "without inflamed skin"):
        P = [h for h in hs if SETS[name](h)]
        e = [D.terms(h, D.read_clock(h, C.CLOCK, _Z["offset"][h.organ]), Y, *(v[:, :n + 1] for v in D.draws(h, n, [SEED, 8, i]))) for i, h in enumerate(P)]
        both += [dict(set=name, arm=arm, **parts(k)) for arm, k in zip(("cases", "controls"), D.solved(e))]
    keep, T.line = T.line, parts
    both.append(dict(set="intensive care", arm="patients", **T.kept(_Z["icu"], Y, n, [SEED, 9])))
    T.line = keep
    pd.DataFrame(both).to_csv(OUT / "turned.csv", index=False)
    pairs = pd.DataFrame(rows)
    pairs.to_csv(OUT / "skin_pairs.csv", index=False)
    # tests
    Q, icu = pd.read_csv(OUT / "companions.csv"), pd.read_csv(EXP / "A612_gene_atlas/output/contexts.csv").query("set == 'icu' and group == 'all organs'").iloc[0]
    Q = Q[(Q.control_common > 3 * Q.control_common_se) & (Q.control_own > 3 * Q.control_own_se)]
    t = []
    for name, col in (("psoriasis", "own"), ("tumours", "own"), ("intensive care", "own_minus_common"), *((s, k) for s in SETS for k in ("own", "own_over_common", "common"))):
        q = Q[Q.set == name]
        value, se = (icu.own_minus_common, (icu.own_minus_common_hi - icu.own_minus_common_lo) / 3.92) if name == "intensive care" else (clock.loc[name, col], clock.loc[name, f"{col}_se"])
        r = D.among(q[col], q[f"{col}_se"], value, se) if len(q) >= 3 else {}
        r = {k: np.log(v) if k.startswith("companion_mean") else v for k, v in r.items()}   # `among` gives ratios
        t.append(dict(test="H616" if len(t) < 3 else "shown", set=name, what=f"{col}, {'difference' if col == 'own_minus_common' else 'ln case / control'}", clock=value, clock_se=se, decided=len(q) >= LEAST, **r))
    t = pd.DataFrame(t).drop_duplicates(["set", "what"])
    h = (t.test == "H616") & t.decided
    t.loc[h, "p_holm"] = multipletests(t[h].p_companion, method="holm")[1]
    t["passed"] = t.p_holm < .05
    t.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(t.round(3).to_string(index=False))
    print(pairs.round(2).to_string(index=False))
    print(pd.DataFrame(both).round(2).T.to_string())


def levels(n=2000):
    """Is the skin's own part lost because the plaque no longer makes its genes? Read on the half of them whose level changes least, and most."""
    limit_threads(8)
    prepare()
    Y, genes, rows = T.yardstick(_Z["sudden"], _Z["genes"]), pd.Index(_Z["genes"]), []
    hs, cs = [], []
    for h in _Z["cohorts"]:
        c = D.read_clock(h, C.CLOCK, _Z["offset"][h.organ])
        if h.cls == "psoriasis" and D.readable(c, h):
            hs.append(h), cs.append(c)
    y = [h.tissue.Y for h in hs]
    change = pd.DataFrame({h.name: v[h.case].mean() - v[~h.case].mean() for h, v in zip(hs, y)}).reindex(genes)      # natural log
    w = change.notna() * [h.case.sum() for h in hs]
    d = ((change.fillna(0) * w).sum(1) / w.sum(1).where(w.sum(1) > 0)).to_numpy()
    P0 = Y.P[:, 0, Y.organs.index("skin")]                                             # folds x (common, own, whole) x 2 x genes
    used = np.any(P0[:, 1] != 0, (0, 1)) & np.isfinite(d)
    half = np.median(np.abs(d[used]))
    for name, keep in (("all genes", np.isfinite(d)), ("level changes least", np.abs(d) <= half), ("level changes most", np.abs(d) > half), ("made less in the plaque", d < -half), ("made more in the plaque", d > half)):
        E = []
        for i, (h, c) in enumerate(zip(hs, cs)):
            R, (U, V) = L.Reading(c, Y, h.organ, programme=(P0 * keep).astype(np.float32)), (v[:, :n + 1] for v in D.draws(h, n, [SEED, 10, i]))
            ref = R.reference()[0]
            E.append(D.arm_equations(c, U, V, [(m[:, :2], S, size) for m, S, size in (R.moments(u) for u in U)], lambda S, R=R, ref=ref: R.regressors(S, ref), R.scale[:2]))
        k = D.pooled(E)
        r = D.log_ratios(k)
        q, row = L.interval(r), dict(genes=name, own_genes=int((used & keep).sum()), median_fold_change=float(np.exp(np.median(np.abs(d[used & keep])))), series=len(hs))
        for a, v in zip(("lesion", "control"), k):
            lo, hi = L.interval(v)
            for j, part in enumerate(PARTS[:2]):
                row |= {f"{a}_{part}": v[0, j], f"{a}_{part}_lo": lo[j], f"{a}_{part}_hi": hi[j]}
        for j, part in enumerate(PARTS):
            row |= {f"ratio_{part}": np.exp(r[0, j]), f"ratio_{part}_lo": np.exp(q[0, j]), f"ratio_{part}_hi": np.exp(q[1, j])}
        row["read"] = bool(row["control_own"] > 3 * (row["control_own_hi"] - row["control_own_lo"]) / 3.92)
        rows.append(row)
        D.log(name, "read")
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "levels.csv", index=False)
    print(t.round(3).T.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["companions", "score", "levels"])
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    companions(a.jobs) if a.stage == "companions" else levels() if a.stage == "levels" else score()
