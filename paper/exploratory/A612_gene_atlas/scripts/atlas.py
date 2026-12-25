"""A612 (registered in paper/docs/registered_experiments.md): every gene against the body's clock, organ by organ; the common and the own part.

    python power612.py             # first: power, exchanged states
    python atlas.py                # ../output/{tests,organs,contexts,catalogue_counts,same_organ_*}.csv, $SCCC_DATA/a612_cache/catalogue.parquet
Aggregates only; hours of death stay in memory.
"""
import copy
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT, TABLE = HERE.parents[1] / "output", X.CACHE / "catalogue.parquet"
SEED, N_BOOT, GROUPS, SPLITS = 612, 1000, 20, 3


BMAL1 = float(C.CLOCK.psi[list(C.CLOCK.genes).index("ARNTL")])


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def hours(angle):
    """Angle of a programme in the clock plane -> hours after the peak of BMAL1."""
    return (np.asarray(angle) - BMAL1) * 12 / np.pi % 24


def load(log=log, axes=X.AXES, groups=("icu",), elsewhere=True, second="hour"):
    """All tissues of the atlas. sudden: with the recorded hour as second state (controlled: memory only), or the organ's own clock (`second="own"`)."""
    m = X.meta()
    S = X.organs(m, axes=axes, hours=second == "hour", own_state=second == "own")
    organs = sorted({t.organ for t in S})
    genes = sorted(set().union(*[t.Y.columns for t in S]) - set(C.EXCLUDED))
    log(len(S), "tissues of", len(organs), "organs,", len({p for t in S for p in t.person}), "donors,", len(genes), "genes")
    own = {o: sum(t.info["own"] for t in S if t.organ == o) for o in organs}
    out = dict(meta=m, sudden=S, organs=organs, genes=genes, offset={o: float(np.angle(z)) if z else 0.0 for o, z in own.items()})
    for g in groups:
        out[g] = [t for t in X.organs(m, g, X.MIN_N, axes) if t.organ in organs]
        log(g, len(out[g]), "tissues,", len({p for t in out[g] for p in t.person}), "donors")
    if elsewhere:
        E = dict(living=X.human(X.LIVING, "living"), baboon=X.baboon(), mouse=X.mouse(), cells=[t for t in X.cells(axes) if t.organ in organs])
        out["elsewhere"] = {k: [X.turned(t, out["offset"][t.organ]) for t in v] for k, v in E.items()}
        log({k: (len(v), "contexts", len({t.organ for t in v}), "organs") for k, v in E.items()})
    return out


def yardstick(tissues, genes, seed=0, learn=None, groups=0):
    return L.Yardstick(tissues, genes, seed=seed, not_axes=C.EXCLUDED, learn=learn, groups=groups)


def yardsticks(tissues, genes, seed=0, learn=None, splits=SPLITS):
    """The same donors split into folds in several ways, with the programmes learned without each of 20 groups of donors at hand."""
    genes = pd.Index(genes)
    return [yardstick(tissues, genes, 1000 * r + seed, learn, GROUPS) for r in range(splits)]


# ---- H612.1: is it time? -----------------------------------------------------------------------------------------------------------------


def number(M):
    """2 x 2 slope -> complex size (real: same hours)."""
    return L.ratio(M, np.broadcast_to(np.eye(2), M.shape)) * 2


def time_check(Ys, draws, detail=False):
    """Alikeness of the programmes learned by the state and by the hour, all organs together, from donors left out of the learning:
    sqrt[(P_h on hour)(P_u on state) / (P_h on state)(P_u on hour)]; 1: the same genes, proportions and hours. (estimate, 95 %) for each part.
    detail: also per organ (organs x parts)."""
    def readings(ref):                                                                 # state read x organ x state learned x part x draws
        return np.stack([[[[number(R[:, k, k]) for k in (0, 1)] for l_ in (0, 1) for R in [ref(o, s, l_)]] for o in Ys[0].organs] for s in (0, 1)])

    def alike(t):
        same = t[0, ..., 0, :, :].real * t[1, ..., 1, :, :].real
        return np.sqrt(np.maximum((t[1, ..., 0, :, :] * t[0, ..., 1, :, :]).real, 0) / np.where(same > 0, same, np.nan))
    z, g = (np.stack([readings(f(Y)) for Y in Ys]) for f in (lambda Y: lambda o, s, l_: Y.reference(o, s=s, learned=l_)[0], lambda Y: Y.reference_groups))      # noqa: E731
    v = draws(np.stack([alike(x.sum(1)).T for x in z]), np.stack([alike(x.sum(1)).T for x in g]))      # draws x parts
    lo, hi = L.interval(v)
    out = {k: (v[0, i], lo[i], hi[i]) for i, k in enumerate(("common", "own"))}
    return (out, np.mean([alike(x)[..., 0] for x in z], 0)) if detail else out


def share_common(Ys, organs, draws):
    """Part of the whole programme of an organ that is the common one: draws x (organs and, last, all organs together)."""
    def share(ref):
        R = np.stack([ref(o)[:, :, 2] for o in organs])                                # organs x draws x (common, own) x 2 x 2
        v = number(R).real
        v = np.concatenate([v, v.sum(0, keepdims=True)])
        return (v[..., 0] / v.sum(-1)).T
    return draws(np.stack([share(lambda o: Y.reference(o)[0]) for Y in Ys]), np.stack([share(Y.reference_groups) for Y in Ys]))


# ---- H612.2: the same organ elsewhere ------------------------------------------------------------------------------------------------------


def match_table(contexts, Y):
    """contexts x organs: how clearly a context shows the own part of every organ (k_own over its rough error, the common part held equal)."""
    M = np.full((len(contexts), len(Y.organs)), np.nan)
    for i, c in enumerate(contexts):
        for j, o in enumerate(Y.organs):
            R = L.Reading(c, Y, o, quick=True)
            N, b = R.equations(np.ones((1, len(c.person))), R.reference()[0])
            left = N[0, 2, 2] - N[0, 2, :2] @ np.linalg.solve(N[0, :2, :2], N[0, :2, 2])
            M[i, j] = L.solve(N, b)[0, 1].real * np.sqrt(max(left, 0))
    return M


def same_organ(contexts, Y, rng, n_perm=10000, any_label=False):
    """Same organ minus other organs. Labels exchanged between the organs of the set; `any_label`: each drawn from all organs (few organs in the set)."""
    M, mine = match_table(contexts, Y), [c.organ for c in contexts]
    here = sorted(set(mine))
    T = np.array([np.mean([M[i] for i in range(len(mine)) if mine[i] == o], 0) for o in here])
    T = T - T.mean(1, keepdims=True)
    own, rng = [Y.organs.index(o) for o in here], np.random.default_rng(rng)
    stat = lambda k: T[np.arange(len(here)), k].mean()                                 # noqa: E731
    null = np.array([stat(rng.integers(0, len(Y.organs), len(here)) if any_label else rng.permutation(own)) for _ in range(n_perm)])
    return dict(difference=stat(own) - null.mean(), p=(1 + np.sum(null >= stat(own) - 1e-12)) / (n_perm + 1), table=pd.DataFrame(T, index=here, columns=Y.organs))


# ---- what a context keeps --------------------------------------------------------------------------------------------------------------------


def kept(contexts, Ys, n_boot, rng, by=None, balance=None):
    """k_common, k_own (real part) pooled over contexts, persons of the contexts and of the yardsticks resampled; `by`: also per group (function of a
    context); balance: person -> weight."""
    rng, Ys = np.random.default_rng(rng), Ys if isinstance(Ys, list) else [Ys]
    W, draws = L.person_weights(contexts, n_boot, rng), L.Draws(n_boot, GROUPS, len(Ys), rng)
    if balance is not None:
        W = [w * np.array([balance.get(p, 0) for p in c.person]) for w, c in zip(W, contexts)]
    E, J = [[] for _ in Ys], [[] for _ in Ys]
    for i in sorted(range(len(contexts)), key=lambda i: contexts[i].organ):
        for r, Y in enumerate(Ys):
            R = L.Reading(contexts[i], Y, contexts[i].organ)
            E[r].append((i, R.equations(W[i], R.reference()[0])))
            if Y.groups:
                J[r].append((i, R.without_groups(W[i][:1])))

    def pool(k):
        both = [np.stack([L.solve(sum(e[0] for i, e in x if i in k), sum(e[1] for i, e in x if i in k)) for x in Q]) if Q[0] else None for Q in (E, J)]
        return line(draws(*both))
    out = pool(set(range(len(contexts))))
    if by is None:
        return out
    g = [by(c) for c in contexts]
    return out, pd.DataFrame([dict(group=v, contexts=g.count(v), samples=sum(len(c.person) for c, h in zip(contexts, g) if h == v), **pool({i for i, h in enumerate(g) if h == v})) for v in dict.fromkeys(g)])


def line(k):
    """k_common, k_own and their difference with centred 95 % intervals."""
    v = np.c_[k.real, k[:, 1].real - k[:, 0].real]
    lo, hi = L.interval(v)
    out = {}
    for i, name in enumerate(("common", "own", "own_minus_common")):
        out |= {name: v[0, i], f"{name}_lo": lo[i], f"{name}_hi": hi[i]}
    return out


# ---- planted programmes and the power table (power612.py) ---------------------------------------------------------------------------------------


def true_parts(beta, organs, o, Y):
    """Planted programme of an organ in the two parts as the yardstick defines them: common = the mean of the other organs, at the size and hour at which
    the yardstick's common programme reads it in this organ."""
    total, P = {a: sum(beta[a]) for a in organs}, Y.mean_programme(o)[0]
    c = np.mean([total[a] for a in organs if a != o], 0)
    c = L.turn(L.ratio(total[o] @ P.T, c @ P.T)) @ c
    return c, total[o] - c


def with_(t, Y=None, states=None):
    t = copy.copy(t)
    t.Y, t.states = t.Y if Y is None else Y, t.states if states is None else states
    return t


def contexts_of(tissues, genes):
    return [L.Context(t, genes, C.EXCLUDED) for t in tissues]


def few(calls):
    """No more false calls at p < .05 than a valid test gives in that many runs (95 %; 4 of 40)."""
    from scipy.stats import binom
    return int(np.sum(calls)) <= binom.ppf(.95, len(calls), .05)


def summary(R):
    """Power table and gates: bias <= .1, coverage >= .90, power >= .80, false calls as a valid test."""
    rows, gate = [], {}
    held = lambda v, name, truth: ((v[f"{name}_lo"] <= truth) & (v[f"{name}_hi"] >= truth)).mean()      # noqa: E731
    a, b = (R[(R.test == "H612.1") & (R.case == c)] for c in ("time", "not time"))
    for part in ("common", "own"):
        rows.append(dict(test="H612.1", case=part, mean=a[f"{part}_est"].mean(), truth=1.0, coverage=held(a, part, 1), power=(a[f"{part}_lo"] > .5).mean(), false_calls=(b[f"{part}_lo"] > .5).mean(), mean_null=b[f"{part}_est"].mean()))
        r = rows[-1]
        gate[f"H612.1 {part}"] = bool(abs(r["mean"] - 1) <= .1 and r["coverage"] >= .9 and r["power"] >= .8 and few(b[f"{part}_lo"] > .5))
    ok = []
    for case, v in R[R.test == "H612.3"].groupby("case"):
        t, call = v.truth_own - v.truth_common, (v.own_minus_common_lo > 0) | (v.own_minus_common_hi < 0)
        rows.append(dict(test="H612.3", case=case, mean=v.own_minus_common.mean(), truth=t.mean(), sd=v.own_minus_common.std(), coverage=held(v, "own_minus_common", t), k_common=v.common.mean(), k_own=v.own.mean(), true_k_common=v.truth_common.mean(), true_k_own=v.truth_own.mean(),
                         **({"false_calls": call.mean()} if case == "equal" else {"power": call.mean()})))
        ok += [abs(rows[-1]["mean"] - t.mean()) <= .1, rows[-1]["coverage"] >= .9, few(call) if case == "equal" else call.mean() >= .8]
    gate["H612.3"] = bool(all(ok))
    for case, v in R[R.test == "H612.2"].groupby("case"):
        name, kept_ = case.split(", ")
        own = kept_ == "own part kept"
        rows.append(dict(test="H612.2", case=case, mean=v.est.mean(), k_common=v.common.mean(), k_own=v.own.mean(), true_k_common=v.truth_common.mean(), true_k_own=v.truth_own.mean(), coverage=min(held(v, "common", v.truth_common), held(v, "own", v.truth_own)),
                         **({"power": (v.p < .0125).mean()} if own else {"false_calls": (v.p < .05).mean()})))
        gate[f"H612.2 {name}"] = bool(gate.get(f"H612.2 {name}", True) and ((v.p < .0125).mean() >= .8 if own else few(v.p < .05)))
    v = R[R.test == "share"]
    if len(v):
        for case, v in (("each organ", v[v.case != "all"]), ("all organs together", v[v.case == "all"])):
            rows.append(dict(test="share of the common part", case=case, mean=v.est.median(), truth=v.truth.median(), sd=(v.est - v.truth).std(), coverage=((v.lo <= v.truth) & (v.hi >= v.truth)).mean()))
    return pd.DataFrame(rows), gate


# ---- scoring -------------------------------------------------------------------------------------------------------------------------------------


def catalogue(contexts, genes):
    """Per tissue and gene: daily size (ln, per unit of clock state), peak in hours after the peak of BMAL1 (body's clock), p (F test), q (Benjamini-Hochberg
    within the tissue)."""
    from statsmodels.stats.multitest import multipletests
    out = []
    for c in contexts:
        b, chi, _ = c.slopes()
        df = len(c.person) - c.basis.shape[1] - 2
        p = (1 + chi / df) ** (-df / 2)                                                # F(2, df) of chi / 2, exact
        out.append(pd.DataFrame(dict(gene=c.genes, tissue=c.info["tissue"], organ=c.organ, group=c.info["set"], donors=len(c.person), size=np.hypot(*b).astype(np.float32), hour=hours(np.arctan2(b[1], b[0])).astype(np.float32), p=p, q=multipletests(p, method="fdr_bh")[1])))
    return pd.concat(out, ignore_index=True)


def new_share(Y, tissues, genes, n_boot, rng, seed):
    """Part of the programmes of one manner of death that sudden deaths do not hold, all organs together (draws): learned in those donors, read in their
    own left-out donors (all of it) and in the yardstick (the parts it holds, times what is kept of them). Donors of both sides left out by groups."""
    O, con = yardstick(tissues, genes, seed, groups=GROUPS), contexts_of(tissues, genes)
    whole = lambda P: P.reshape(len(P), -1, 3, *P.shape[-2:])[:, :, 2]                 # noqa: E731  folds x groups x 2 x genes
    held = lambda k, there: number(np.einsum("dpxy,dpyz->dxz", L.turn(k), there)).real      # noqa: E731
    solve = lambda E: L.solve(sum(e[0] for e in E), sum(e[1] for e in E))              # noqa: E731
    stay = O.left_in()
    top, low = np.zeros(1 + 2 * GROUPS), np.zeros(1 + 2 * GROUPS)                      # everybody; without a group of these donors; without one of the yardstick's
    for i, o in enumerate(O.organs):
        axes = np.concatenate([Y.V[k][0] for k, a in enumerate(Y.organ) if a == o])
        g, P = O.without(o, np.concatenate([O.P[:, 0, i, 2:3], whole(O.left_out(o))], 1), genes, axes)
        all_ = number(O.read(g, P[:, :1])[i][0]).real[0]
        low += np.r_[all_, number(O.read_groups(g, P[:, 1:])[i][:, 0]).real, np.repeat(all_, GROUPS)]
        R = [(j, L.Reading(c, Y, o)) for j, c in enumerate(con) if c.organ == o]
        ref = {j: r.reference()[0] for j, r in R}
        k, kg = (solve([r.equations(w(j), ref[j]) for j, r in R]) for w in (lambda j: np.ones((1, len(con[j].person))), lambda j: stay[j]))
        ky = solve([r.without_groups(np.ones((1, len(con[j].person)))) for j, r in R])
        M, lam = np.broadcast_to(P.mean(0), (len(Y.P), *P.shape[1:])), Y.reference(o)[1]
        there = Y.split(Y.read(g, M), o, lam)[0][0]                                    # (common, own) x programmes x 2 x 2
        less = Y.split(Y.read(g, M[:, :1], Y.left_in()), o, lam)[0][:, :, 0]
        top += np.r_[held(k, there[None, :, 0]), held(kg, np.moveaxis(there[:, 1:], 1, 0)), held(ky, less)]
    v, rng = 1 - top / low, np.random.default_rng(rng)
    out = np.full(1 + n_boot, v[0])
    for d in (v[1:1 + GROUPS], v[1 + GROUPS:]):
        out[1:] += rng.standard_normal((n_boot, GROUPS)) @ (d - d.mean()) * np.sqrt((GROUPS - 1) / GROUPS)
    return out


def main():
    from statsmodels.stats.multitest import multipletests
    warnings.filterwarnings("ignore")
    limit_threads(8)
    import json
    gate = json.load(open(OUT / "gate.json"))
    rng, tests = np.random.default_rng(SEED), []
    Z = load(groups=("icu", "slow"))
    m, genes, organs = Z["meta"], Z["genes"], Z["organs"]
    Ys, draws = yardsticks(Z["sudden"], genes), L.Draws(N_BOOT, GROUPS, SPLITS, rng)
    log("yardsticks learned")
    r, by_hour = time_check(Ys, draws, detail=True)
    for k, v in r.items():
        tests.append(dict(test="H612.1", what=f"{k} part, by the clock and by the hour", value=v[0], lo=v[1], hi=v[2], gate=gate[f"H612.1 {k}"], passed=bool(gate[f"H612.1 {k}"] and v[1] > .5)))
    rows, share = [], share_common(Ys, organs, draws)
    lo, hi = L.interval(share)
    for i, o in enumerate(organs):
        rows.append(dict(organ=o, tissues=Ys[0].organ.count(o), donors=len({p for x in Z["sudden"] if x.organ == o for p in x.person}), share_common=share[0, i], lo=lo[i], hi=hi[i], common_part_by_hour=by_hour[i, 0], own_part_by_hour=by_hour[i, 1], offset_h=Z["offset"][o] * 12 / np.pi))
    organs_ = pd.DataFrame(rows).set_index("organ")
    con = {g: contexts_of([with_(t, states=t.states[:1]) for t in Z[g]], genes) for g in ("sudden", "icu", "slow")}
    A = pd.concat([catalogue(v, genes) for v in con.values()], ignore_index=True)
    A.to_parquet(TABLE)
    n = A[A.q < .05].groupby(["group", "tissue"]).size().rename("genes_q05").reset_index()
    n.merge(A.drop_duplicates(["group", "tissue"])[["group", "tissue", "organ", "donors"]]).to_csv(OUT / "catalogue_counts.csv", index=False)
    log("catalogue written")
    # H612.2
    p = {}
    for name, tissues in Z["elsewhere"].items():
        q = same_organ(contexts_of(tissues, genes), Ys[0], rng, any_label=name == "living")
        q["table"].to_csv(OUT / f"same_organ_{name}.csv")
        own = [q["table"].loc[o].rank(ascending=False)[o] for o in q["table"].index]
        p[name] = q["p"]
        tests.append(dict(test="H612.2", what=f"own part, same organ: {name}", value=q["difference"], p=q["p"], organs=len(own), best=int(np.sum(np.array(own) == 1)), median_rank=float(np.median(own)), gate=gate[f"H612.2 {name}"]))
    use = [k for k in p if gate[f"H612.2 {k}"]]
    holm = dict(zip(use, multipletests([p[k] for k in use], method="holm")[1])) if use else {}
    for t in tests:
        if t["test"] == "H612.2":
            k = t["what"].split(": ")[1]
            t |= dict(p_holm=holm.get(k, np.nan), passed=bool(holm.get(k, 1) < .05))
    log("same organ done")
    # H612.3 and all other contexts
    E = []
    for name in ("icu", "slow"):
        r, per = kept(con[name], Ys, N_BOOT, rng, by=lambda c: c.organ)
        E.append(dict(set=name, group="all organs", **r))
        E += [dict(set=name, **v) for v in per.to_dict("records")]
        a = m.drop_duplicates("donor").set_index("donor")
        key = lambda d: a.loc[d].age.astype(str) + "|" + a.loc[d].male.astype(str)      # noqa: E731
        d1, d0 = (list({x for c in con[g] for x in c.person}) for g in (name, "sudden"))
        k1, k0 = key(d1), key(d0)
        ratio_ = (k0.value_counts(normalize=True) / k1.value_counts(normalize=True)).reindex(k1).fillna(0).clip(upper=5)
        E.append(dict(set=name, group="all organs, age and sex balanced", **kept(con[name], Ys, N_BOOT, rng, balance=dict(zip(k1.index, ratio_)))))
        ns = new_share(Ys[0], Z[name], genes, N_BOOT, rng, 1)
        E.append(dict(set=name, group="programme not held by sudden deaths", common=ns[0], **dict(zip(("common_lo", "common_hi"), L.interval(ns)))))
        if name == "icu":
            tests.append(dict(test="H612.3", what="intensive care, own minus common part kept", value=r["own_minus_common"], lo=r["own_minus_common_lo"], hi=r["own_minus_common_hi"], gate=gate["H612.3"], passed=bool(gate["H612.3"] and (r["own_minus_common_lo"] > 0 or r["own_minus_common_hi"] < 0))))
        log(name, "done")
    sets = {**{k: contexts_of(v, genes) for k, v in Z["elsewhere"].items()}, "dish": contexts_of([X.turned(t, Z["offset"][t.organ]) for t in X.human(X.DISH, "dish")], genes)}
    for name, c in sets.items():
        r, per = kept(c, Ys, N_BOOT, rng, by=lambda v: v.name)
        E.append(dict(set=name, group="all", **r))
        E += [dict(set=name, **v) for v in per.to_dict("records")]
        if name in ("cells", "baboon", "mouse"):
            by = (lambda v: f"cell type: {v.info['cell']}") if name == "cells" else (lambda v: f"organ: {v.organ}")
            E += [dict(set=name, **v) for v in kept(c, Ys, N_BOOT, rng, by=by)[1].to_dict("records")]
        log(name, "done")
    Z0 = load(groups=("icu",), elsewhere=False, axes=0)                                # as measured: main axes of expression left in
    Y0 = yardsticks(Z0["sudden"], genes, learn=(0,))
    E.append(dict(set="icu", group="all organs, as measured", **kept(contexts_of(Z0["icu"], genes), Y0, N_BOOT, rng)))
    s0 = share_common(Y0, organs, draws)[:, -1]
    pd.DataFrame(E).to_csv(OUT / "contexts.csv", index=False)
    for what, v in (("share of the common part, all organs", share[:, -1]), ("share of the common part, all organs, as measured", s0)):
        lo, hi = L.interval(v)
        tests.append(dict(test="estimate", what=what, value=v[0], lo=lo, hi=hi))
    organs_.join(pd.DataFrame(E)[lambda d: d.set == "icu"].set_index("group")[["common", "own"]].add_prefix("icu_")).to_csv(OUT / "organs.csv")
    tests = pd.DataFrame(tests)
    tests.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
    print(tests.round(4).to_string(index=False))
    print(organs_.round(2).to_string())
    print(pd.DataFrame(E)[lambda d: d.contexts.isna() | (d.set.isin(["icu", "slow", "living", "dish"]))].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
