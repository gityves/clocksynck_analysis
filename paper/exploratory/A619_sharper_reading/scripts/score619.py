"""A619, scoring: tests, diseases, organ systems, cohorts and the table of conditions. Rules as registered, details as in the power note.

    python a619.py score                  # ../output/{tests,diseases,systems,cohorts,table}.csv
    python a619.py score --exchanged 1    # test of this code on exchanged labels: ../output/exchanged/"""
import json
import pickle

import a619 as Q
import kept as K
import numpy as np
import pandas as pd

M, EXP = Q.M, Q.EXP
Z80 = 0.8416                                                             # 80 % power
READ = 0.5                                                               # a class is read if the error of its log size is below this (as A618)
OLD = EXP / "A618_room_for_repair/output"
DONORS = "the only controls are organ donors"


def likelihoods(R, measure):
    out = []
    for r in R:
        B = M.resample(r["case"], r["st"], r["unit"], np.random.default_rng([Q.SEED, 40, r["i"]]), Q.N_BOOT)[0]
        out.append(K.likelihood(**Q.moments(r, r["case"], B, measure)))
    return np.array(out)


def limits(p, widen):
    e, lo, hi = K.own_limits(p, widen)
    return dict(estimate=np.exp(e), lower=np.exp(lo), upper=np.exp(hi), sd=(hi - lo) / 2 / K.Z95 / widen)


def by_group(L, group, widen):
    """Own limits, value expected from the other groups, and whether a loss holds without any one cohort."""
    names, own, drawn, h = K.fit(L, group)
    rows = []
    for d, o, w in zip(names, own, drawn):
        k = np.flatnonzero(np.asarray(group) == d)
        holds = len(k) > 1 and all(K.own_limits(K.disease(L[k[k != i]], h["tau_weights"]), widen)[2] < 0 for i in k)
        rows.append(dict(disease=d, cohorts=len(k), **limits(o, widen), holds=holds, **dict(zip(("expected", "expected_lower", "expected_upper"), np.exp(K.drawn_limits(w))))))
    return pd.DataFrame(rows), h


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    out = np.empty(len(p))
    out[o] = np.minimum(np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))), 1)
    return out


def persons(R):
    n = lambda k: int(sum(k(r).sum() for r in R))                        # noqa: E731
    return dict(cases=n(lambda r: r["case"]), controls=n(lambda r: ~r["case"]))


def link(Q_, seed):
    """Outputs per unit of the clock (P / S), case over control, pooled over cohorts; persons drawn again. Beside the size, not for verdicts."""
    s = np.zeros((2, 2, Q.N_BOOT + 1))
    for r in Q_:
        B = np.vstack([np.ones(len(r["case"])), M.resample(r["case"], r["st"], r["unit"], np.random.default_rng([*seed, r["i"]]), Q.N_BOOT)[0]])
        for a, k in enumerate((r["case"], ~r["case"])):
            v = B * (k * r["w"])
            n = Q.weight(r) / np.maximum(v.sum(1), 1e-9)
            s[a] += n * np.array([v @ r["p"], v @ r["q"] * np.sqrt(r["y2"].mean() / r["x2"].mean())])
    with np.errstate(invalid="ignore", divide="ignore"):
        g = (s[0, 0] / s[0, 1]) / (s[1, 0] / s[1, 1])
    return dict(link=g[0], link_lower=np.nanquantile(g[1:], .05), link_upper=np.nanquantile(g[1:], .95))


def verdict(r, axes, need):
    """Registered rule. axes: hour and day rows of A618 for this condition; they can only speak against."""
    if r is None:
        return "not known", DONORS
    hour = axes[axes.axis == "hours"]
    if r.upper < 1 and r.estimate < .8 and r.holds:
        return "something to restore", f"size {r.estimate:.2f}"
    if len(hour) and (hour.beyond & hour.agree).all():
        return "something to restore", "hour"
    away = axes[axes.beyond]
    if len(away) and r.lower > .7:
        return "not known", "size kept, but " + ", ".join(f"{'hour' if a.axis == 'hours' else 'clock against the day'} {a.estimate:+.1f} ({a.reading})" for a in away.itertuples())
    if r.lower > .8:
        return "little to restore", ""
    if r.lower > .7:
        return "less than a known disturbance", ""
    if r.upper < 1:
        return "not known", f"smaller ({r.estimate:.2f}) in one cohort only" if r.sources == 1 else f"smaller ({r.estimate:.2f}), not beyond the margin or not without one cohort"
    return "not known", f"too few persons: about {need} cases and as many controls"


def exchange(R, O, seed):
    """Labels exchanged within strata or pairs; conditions of organs after death drawn from their error."""
    rng = np.random.default_rng([Q.SEED, 60, seed])
    return [dict(r, case=M.resample(r["case"], r["st"], r["unit"], rng, 1)[1][0]) for r in R], {c: o | dict(rhythm=o["rhythm"] | dict(log=rng.normal(0, o["rhythm"]["null_sd"]))) for c, o in O.items()}


def main(exchanged=None):
    gate = json.load(open(Q.OUT / "gate.json"))
    R = Q.main_pool(pickle.load(open(Q.OUT / "terms.pkl", "rb")))
    O = pickle.load(open(Q.OUT / "organs.pkl", "rb"))                    # organs after death: one more source in the table
    OUT = Q.OUT
    if exchanged is not None:
        R, O = exchange(R, O, exchanged)
        OUT = Q.OUT / "exchanged"
        OUT.mkdir(exist_ok=True)
    group = Q.disease_of(R)
    names = list(dict.fromkeys(group))
    system = [Q.SYSTEM.get(g, g) for g in group]
    L = {m: likelihoods(R, m) for m in Q.MEASURES}

    # classes
    D = []
    for m, label in Q.MEASURES.items():
        T, h = by_group(L[m], group, gate[m]["widen"])
        T.insert(0, "measure", label)
        if m == "rhythm":
            hyper = h
            for k, d in enumerate(T.disease):
                Qd = [r for r, g in zip(R, group) if g == d]
                for c, v in (Q.p_values(Qd, [1, k]) | link(Qd, [Q.SEED, 41]) | persons(Qd)).items():
                    T.loc[k, c] = v
            ok = T.sd < READ
            T.loc[ok, "p_holm"] = holm(T.p[ok])
        D.append(T)
    D = pd.concat(D)
    D.to_csv(OUT / "diseases.csv", index=False)

    systems = pd.concat([by_group(L[m], system, gate[m]["widen"])[0].assign(measure=label) for m, label in Q.MEASURES.items()]).rename(columns=dict(disease="system"))
    systems.to_csv(OUT / "systems.csv", index=False)

    # pool
    rows = []
    for m, label in Q.MEASURES.items():
        h = hyper if m == "rhythm" else K.fit(L[m], group)[3]
        w = gate[m]["widen"]
        rows.append(dict(measure=label, cohorts=len(R), diseases=len(names), mean=np.exp(h["mean"]), lower=np.exp(h["mean"] + w * (h["mean_lower"] - h["mean"])), upper=np.exp(h["mean"] + w * (h["mean_upper"] - h["mean"])), between_diseases=h["omega"], between_cohorts=h["tau"]))
    p = Q.p_values(R, [0, 0])
    rows[0] |= p | link(R, [Q.SEED, 42]) | {"H619.1": bool(rows[0]["lower"] > .8), "H619.2": bool(p["p"] < .05 and rows[0]["mean"] < 1)}
    tests = pd.DataFrame(rows)
    tests.to_csv(OUT / "tests.csv", index=False)

    # cohorts, each on its own
    C = pd.DataFrame([dict(cohort=r["name"], disease=g, design=r["design"], measure=label, **persons([r]), **limits(np.exp(l - l.max()), gate[m]["widen"]), genes=r["genes"]) for m, label in Q.MEASURES.items() for r, g, l in zip(R, group, L[m])])
    C.to_csv(OUT / "cohorts.csv", index=False)

    # table
    LO, GO = list(L["rhythm"]), list(group)
    for c, o in O.items():
        e = o["rhythm"]
        sd = np.hypot(max(e["sd"], e["null_sd"]), o["structure_sd"])
        LO.append(-.5 * ((K.TH - e["log"]) / sd) ** 2)
        GO.append(c)
    T, _ = by_group(np.array(LO), GO, gate["rhythm"]["widen"])
    T = T.rename(columns=dict(cohorts="sources")).set_index("disease")
    old = pd.read_csv(OLD / "verdicts.csv").set_index("disease")
    axes = pd.read_csv(OLD / "room.csv").query("axis in ('hours', 'day')")
    clock = D[D.measure == Q.MEASURES["clock"]].set_index("disease")
    target = -np.log(.8) / (K.Z95 * gate["rhythm"]["widen"] + Z80)        # error at which an unchanged rhythm is called "little to restore" in 80 % of cases
    out = []
    for d in old.index:
        r = T.loc[d] if d in T.index else None
        Qd = [x for x, g in zip(R, group) if g == d]
        n = persons(Qd)
        n = dict(cases=n["cases"] + O.get(d, {}).get("cases", 0), controls=n["controls"] + O.get(d, {}).get("controls", 0))
        need = "" if r is None else int(np.ceil(2 / (1 / n["cases"] + 1 / n["controls"]) * (r.sd / target) ** 2 / 10) * 10)
        v, why = verdict(r, axes[axes.disease == d], need)
        out.append(dict(disease=d, verdict=v, reason=why, **({} if r is None else {k: r[k] for k in ("sources", "estimate", "lower", "upper", "sd", "holds", "expected", "expected_lower", "expected_upper")}), organs_after_death=O[d]["tissues"] if d in O else 0, **n, persons_per_arm_needed=need,
                        **({f"clock_{k}": clock.loc[d, k] for k in ("estimate", "lower", "upper")} if d in clock.index else {}), verdict_a618=old.verdict[d]))
    out = pd.DataFrame(out)
    out["order"] = out.verdict.map({k: i for i, k in enumerate(("something to restore", "little to restore", "less than a known disturbance", "not known"))})
    out = out.sort_values(["order", "lower"], ascending=[True, False]).drop(columns="order")
    out.to_csv(OUT / "table.csv", index=False)

    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 300, "display.max_colwidth", 90)
    print(tests.round(4).T.to_string(), "\n")
    print(D[D.measure == Q.MEASURES["rhythm"]].drop(columns="measure").sort_values("p").round(3).to_string(index=False), "\n")
    print(systems.round(2).to_string(index=False), "\n")
    print(out[["disease", "verdict", "reason", "sources", "estimate", "lower", "upper", "expected", "clock_estimate", "verdict_a618"]].round(2).to_string(index=False))
    print(out.verdict.value_counts().to_dict())
