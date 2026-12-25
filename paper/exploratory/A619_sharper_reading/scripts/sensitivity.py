"""A619, after scoring (shown, not registered): do the verdicts and the pooled result depend on choices of the analysis, on one cohort, or on a kind of cohort?

    python sensitivity.py variants --jobs 6      # ../output/{sensitivity,sensitivity_counts}.csv, 18 min
    python sensitivity.py tables                 # ../output/{subpools,firm,limits_against_a618}.csv

Every variant repeats the reading from the expression on, organs after death included; the limits keep the factor of the gate. `present outputs`: the 115
genes with equal rights of A582 / A618 in the new model."""
import argparse
import json
import pickle
import warnings
from pathlib import Path

import a619 as Q                                                         # sets the paths
import kept as K
import numpy as np
import pandas as pd
import score619 as S

M, C, O, OUT = Q.M, Q.C, Q.O, Q.OUT
VARIANTS = {"registered": {}, "as measured (no axes out)": dict(axes=0), "5 axes out": dict(axes=5), "20 axes out": dict(axes=20), "penalty 0.3": dict(penalty=.3), "penalty 3": dict(penalty=3.0),
            "genes near clock genes kept": dict(near=True), "present outputs": dict(present=True)}
_learned, _training = O.score, O.training


def set_up(axes=10, penalty=1.0, near=False, present=False):
    Q.AXES, O.PENALTY = axes, penalty
    O.training = (lambda drop_near=True: _training(False)) if near else _training
    Q.PRESENT = present


def terms(jobs):
    Q._T[:] = [c for c in M.contrasts() if c["source"] == "same"]
    with Q.Pool(jobs) as p:
        return [r for r in p.map(Q.cohort, range(len(Q._T)), chunksize=1) if r]


def table(R, O_, widen):
    """Class by class: size with limits, organs after death as one more source, and the lowest lower limit when one cohort is left out."""
    group = Q.disease_of(R)
    L = list(S.likelihoods(R, "rhythm"))
    for c, o in O_.items():
        L.append(-.5 * ((K.TH - o["rhythm"]["log"]) / np.hypot(max(o["rhythm"]["sd"], o["rhythm"]["null_sd"]), o["structure_sd"])) ** 2)
        group.append(c)
    T, h = S.by_group(np.array(L), group, widen)
    for d in T.index:
        k = np.flatnonzero(np.asarray(group) == T.disease[d])
        T.loc[d, "lower_without_one"] = np.exp(min(K.own_limits(K.disease([L[j] for j in k if j != i], h["tau_weights"]), widen)[1] for i in k)) if len(k) > 1 else np.nan
    T["by_size"] = np.select([T.lower > .8, T.lower > .7, T.upper < 1], ["little", "less than known", "smaller"], "open")
    return T, h


def subpools(R, widen):
    group = np.array(Q.disease_of(R))
    organ = np.array([Q.SYSTEM.get(g, g) for g in group])
    pairs = np.array([r["design"] == "pairs" for r in R])
    n = np.array([len(r["case"]) for r in R])
    cuts = {"all": n > 0, "separate persons": ~pairs, "lesion against own tissue": pairs, "without skin": organ != "skin", "skin": organ == "skin", "without psoriasis": group != "psoriasis", "without brain, nerve, eye": organ != "brain, nerve, eye", "without skin and brain": ~np.isin(organ, ["skin", "brain, nerve, eye"]),
            "without the five largest cohorts": n < np.sort(n)[-5]}
    rows = []
    for i, (name, k) in enumerate(cuts.items()):
        Rk = [r for r, a in zip(R, k) if a]
        h = K.fit(S.likelihoods(Rk, "rhythm"), group[k])[3]
        obs = np.zeros(2)
        for r in Rk:
            for a, e in enumerate((r["case"], ~r["case"])):
                obs[a] += Q.weight(r) * ((e * r["w"]) @ r["p"]) / (e * r["w"]).sum()
        rows.append(dict(cohorts=int(k.sum()), pool=name, **S.persons(Rk), mean=np.exp(h["mean"]), lower=np.exp(h["mean"] + widen * (h["mean_lower"] - h["mean"])), upper=np.exp(h["mean"] + widen * (h["mean_upper"] - h["mean"])), all_persons_equal=float(np.exp(M.log_strength(*obs))), **Q.p_values(Rk, [2, i]), **S.link(Rk, [Q.SEED, 43])))
    return pd.DataFrame(rows)


def firm():
    """Every condition with a verdict or a smaller rhythm: does it hold in the six other settings, without any one cohort, and is its hour read (A618)?"""
    T = pd.read_csv(OUT / "sensitivity.csv")
    six = [v for v in VARIANTS if v not in ("registered", "present outputs")]
    lo, hi = (T.pivot(index="disease", columns="variant", values=k)[six] for k in ("lower", "upper"))
    one = T[T.variant == "registered"].set_index("disease").lower_without_one
    H = pd.read_csv(S.OLD / "room.csv").query("axis == 'hours'").groupby("disease").inside.all()
    t = pd.read_csv(OUT / "table.csv").set_index("disease")
    t = t[t.lower.notna() & ((t.lower > .7) | (t.upper < 1))]
    out = t[["verdict", "estimate", "lower", "upper", "sources", "cases", "controls"]].assign(lowest_lower=lo.min(1), highest_upper=hi.max(1), lower_without_one=one)
    out["hour"] = [("within 1 h of controls" if H[d] else "too weakly read or beyond 1 h") if d in H.index else "not read" for d in out.index]
    m = np.where(out.lower > .8, .8, np.where(out.lower > .7, .7, np.nan))
    out["every_setting"] = np.where(np.isnan(m), out.highest_upper < 1, out.lowest_lower > m)
    out["without_one_cohort"] = out.lower_without_one > m
    return out.reset_index()


def against_a618():
    """Strength of the clock genes alone, class by class: limits of A618 and limits of this model (spread between cohorts counted once, never left out)."""
    new, old = pd.read_csv(OUT / "diseases.csv"), pd.read_csv(S.OLD / "classes.csv")
    new = new[new.measure == Q.MEASURES["clock"]].set_index("disease")[["cohorts", "estimate", "lower", "upper"]]
    old = old[old.primary & (old.controls_from == "main pool") & (old.sd < S.READ)].set_index("disease")[["strength", "lower", "upper"]]
    T = new.join(old, rsuffix="_a618", how="inner")
    T["width_ratio"] = np.log(T.upper / T.lower) / np.log(T.upper_a618 / T.lower_a618)
    T["cohorts_class"] = np.select([T.cohorts >= 5, T.cohorts > 1], ["5 or more", "2 to 4"], "1")
    return T.reset_index()


def tables():
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 80)
    P = subpools(Q.main_pool(pickle.load(open(OUT / "terms.pkl", "rb"))), json.load(open(OUT / "gate.json"))["rhythm"]["widen"])
    P.to_csv(OUT / "subpools.csv", index=False)
    F = firm()
    F.to_csv(OUT / "firm.csv", index=False)
    W = against_a618()
    W.to_csv(OUT / "limits_against_a618.csv", index=False)
    print(P.round(4).to_string(index=False), "\n\n", F.round(3).to_string(index=False), "\n\n", W.groupby("cohorts_class").width_ratio.median().round(2).to_dict(), "lower limit above 0.80, now and in A618:", int((W.lower > .8).sum()), int((W.lower_a618 > .8).sum()), "of", len(W))


def variants(jobs):
    widen = json.load(open(OUT / "gate.json"))["rhythm"]["widen"]
    _training()
    _training(False)
    M.A._P["shared"] = C.shared_programme()
    keep, Q.OUT, Q.N_SETS = Q.OUT, OUT / "sensitivity", 500
    Path(Q.OUT).mkdir(exist_ok=True)
    out = []
    for name, v in VARIANTS.items():
        set_up(**v)
        if name == "registered":
            R, organs = Q.main_pool(pickle.load(open(OUT / "terms.pkl", "rb"))), pickle.load(open(OUT / "organs.pkl", "rb"))
        else:
            R = terms(jobs)
            Q.stage_organs(argparse.Namespace(jobs=jobs))
            organs = pickle.load(open(Q.OUT / "organs.pkl", "rb"))
        T, h = table(R, organs, widen)
        out.append(T.assign(variant=name, mean=np.exp(h["mean"])))
        Q.log(name, "done")
    Q.OUT = keep
    T = pd.concat(out)
    T.to_csv(OUT / "sensitivity.csv", index=False)
    N = T.groupby("variant", sort=False).agg(mean=("mean", "first"), sd=("sd", "median"), little=("by_size", lambda v: (v == "little").sum()), less=("by_size", lambda v: (v == "less than known").sum()), smaller=("by_size", lambda v: (v == "smaller").sum())).reset_index()
    N.to_csv(OUT / "sensitivity_counts.csv", index=False)
    print(N.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("variants", "tables"))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    Q.limit_threads(4)
    variants(a.jobs) if a.stage == "variants" else tables()
