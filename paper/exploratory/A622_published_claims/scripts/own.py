"""A622, steps 3 and 4: the public data behind the published claims, read by one rule (H622.1), and the same diseases in other patients (H622.2).

    python own.py terms --jobs 6     # ../output/own_terms.pkl, per-sample terms of every series; prints numbers of people only
    python own.py power --jobs 6     # groups exchanged, losses planted: ../output/own_power.{csv,json}; the real groups are not compared
    python own.py score              # ../output/own_{series,pools,without_one}.csv, other_patients.csv

Hours not known: size of the rhythm that clock genes and outputs share (A619, limits widened). Hours known: amplitude of the clock state against the hour (A592 / A593).
Controlled access: none (public series only)."""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(EXP / "A619_sharper_reading/scripts")]
import a619 as Q  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

M, K, C = Q.M, Q.K, Q.C
sys.path.append(str(EXP / "A592_mouse_disease/scripts"))
import a592 as H  # noqa: E402
import score619 as S  # noqa: E402
import timed as T  # noqa: E402

OUT, LIST = HERE.parents[1] / "output", HERE.parents[1]
SEED, N_DRAWS, N_BOOT = 622, 300, 4000
LOSSES = (1.0, .8, .7)
C_ = M.K.C


def new(name, bundle, **kw):
    return C_(name, "A622", bundle, M.K.ALL, **kw)


NEW = {"GSE53306": new("ulcerative colitis, colon (GSE53306)", "c622_colon_gse53306"),
       "GSE182120": new("type 2 diabetes, muscle (GSE182120)", "c622_muscle_gse182120", strata="batch"),
       "GSE249298": new("type 2 diabetes, fat (GSE249298)", "c622_fat_gse249298"),
       "GSE131617": new("Alzheimer, frontal cortex (GSE131617)", "c622_brain_gse131617"),
       "GSE138260": new("Alzheimer, brain (GSE138260)", "c622_brain_gse138260"),
       "GSE29378": new("Alzheimer, hippocampus (GSE29378)", "c622_brain_gse29378", strata="batch") | dict(min_stratum=4),
       "GSE174415": new("preterm birth, placenta (GSE174415)", "c622_placenta_gse174415"),
       "GSE6011": new("Duchenne, muscle (GSE6011)", "c622_muscle_gse6011"),
       "GSE48350": new("Alzheimer, postcentral gyrus (GSE48350)", "c622_brain_gse48350"),
       "GSE5281": new("Alzheimer, visual cortex (GSE5281)", "c622_brain_gse5281"),
       "GSE120642": new("limb ischaemia, muscle (GSE120642)", "c622_muscle_gse120642"),
       "GSE55235": new("rheumatoid arthritis, synovium (GSE55235)", "c622_synovium_gse55235"),
       "GSE3307": new("Duchenne, muscle (GSE3307)", "c622_muscle_gse3307")}
SEEN = {"GSE109142": "ulcerative colitis, rectum (PROTECT)", "GSE117993": "colitis, rectum (RISK)", "GSE76925": "COPD, lung (GSE76925)", "GSE47460": "lung fibrosis (LGRC)", "GSE75010": "preeclampsia, placenta",
        "GSE135251": "fatty liver, fibrosis 3-4 against 0-1 (GSE135251)", "GSE126848": "fatty liver (GSE126848)", "GSE57338": "heart failure (GSE57338)", "GSE5406": "heart failure (GSE5406)"}
SERIES = {"GSE104674": ("adipose_t2d_gse104674", "T2D", "lean healthy"), "GSE182117": ("myotube_t2d_gse182117", "T2D_CTL", "NGT_CTL")}      # several hours per person
DEATH = {"GSE202537": ("psychosis, caudate", "corrected.tod")}           # one recorded hour of death per person (hours after sunrise, -6 to 18)


# ---- hours known ---------------------------------------------------------------------------------------------------------------------


class Free(T.Animals):
    """One sample per person at its own hour: groups are exchanged among all persons."""

    def permuted(self, rng):
        return rng.permutation(self.case)


def with_hours(acc) -> dict:
    """State of the clock per sample, its hour and group (person means are removed by the design)."""
    if acc in DEATH:
        name, col = DEATH[acc]
        c = next(c for c in M.contrasts() if c["name"] == name)
        X, case, *_ = M.load_contrast(c)
        m = M.K.select(pd.read_csv(M.ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)[0]
        hour, person = m[col].to_numpy(float), None
    else:
        folder, a, b = SERIES[acc]
        x, m, kind = H.expression("human", folder)
        k = (m.arm.isin([a, b]) & m.hour.notna()).to_numpy()
        X, m = H.build(x[k], kind), m[k]
        case, hour, person = (m.arm == a).to_numpy(), m.hour.to_numpy(float), m.person.astype(str).to_numpy()
    clock = C.restrict(C.CLOCK, X.level.index)
    z = C._set_terms(X, clock, case.astype(str))[0]
    return dict(z=z[:, None], hour=hour, case=case, person=person, genes=len(clock.genes), persons=(int(case.sum()), int((~case).sum())) if person is None else tuple(len(set(person[case == v])) for v in (True, False)))


def design(r):
    return Free(r["hour"], r["case"]) if r["person"] is None else T.Persons(r["hour"], r["case"], r["person"])


ratio = lambda a: a[..., 0, 0] / a[..., 1, 0]                            # noqa: E731


def exchanged_hours(r, n, rng):
    d = design(r)
    return np.log(np.abs([ratio(d.amplitudes(r["z"], d.permuted(rng))) for _ in range(n)]))


def normal(e, sd):
    return -.5 * ((K.TH - e) / sd) ** 2


# ---- hours not known -------------------------------------------------------------------------------------------------------------------


def terms(k):
    acc, c = list(NEW.items())[k]
    Q.limit_threads(2)
    warnings.filterwarnings("ignore")
    X, case, st, unit, w = M.load_contrast(c)
    r = Q.sample_terms(X, np.array([f"{a}|{s}" for a, s in zip(case, st)]), Q.N_SETS, (SEED, 100 + k))
    M.log(acc, c["name"], "cases", int(case.sum()), "controls", int((~case).sum()), "outputs", r and r["genes"], "clock genes", len(C.restrict(C.CLOCK, X.level.index).genes))
    return acc, r and dict(r, name=c["name"], design="groups", bundle=c["bundle"], case=case, st=st, unit=unit, w=w, i=100_000 + k)


def stage_terms(a):
    Q.O.training()                                                        # shared with the workers (forked)
    with Pool(a.jobs) as p:
        R = {k: r for k, r in p.map(terms, range(len(NEW)), chunksize=1) if r}
    old = {r["name"]: r for r in pickle.load(open(Q.OUT / "terms.pkl", "rb"))}
    R |= {k: old[v] for k, v in SEEN.items()}
    H = {k: with_hours(k) for k in [*SERIES, *DEATH]}
    pickle.dump(dict(size=R, hours=H), open(OUT / "own_terms.pkl", "wb"))
    for k, r in H.items():
        M.log(k, "hours known, people", r["persons"], "samples", len(r["z"]), "clock genes", r["genes"])


def planted(r, case, truth):
    """The cases give up a share of the rhythm, the noise stays (as `a619.run`)."""
    share = np.where(case, 1 - truth**2, 0) * r["x2"] / r["x2"].mean()
    P, V = max(np.average(r["p"], weights=r["w"]), 0), max(np.average(r["q"], weights=r["w"]), 0)
    return dict(p=r["p"] - share * P, x2=r["x2"] - share * V, y2=r["y2"] - share * min(P * P / max(V, 1e-9), .9 * r["y2"].mean()))


def exchanged(args):
    """Likelihoods with the groups exchanged within strata, N_DRAWS x LOSSES x TH."""
    acc, r = args
    Q.limit_threads(1)
    rng = np.random.default_rng([SEED, 20, r["i"]])
    out = np.zeros((N_DRAWS, len(LOSSES), len(K.TH)), np.float32)
    for d in range(N_DRAWS):
        case = M.resample(r["case"], r["st"], r["unit"], rng, 1)[1][0]
        B = M.resample(case, r["st"], r["unit"], rng, 300)[0]
        for j, t in enumerate(LOSSES):
            out[d, j] = K.likelihood(**Q.moments(r, case, B, "rhythm", **planted(r, case, t)))
    return acc, out


def agreement(r):
    """(clock with outputs, 95th centile of matched gene sets with outputs), both groups together: is there a rhythm to read at all?"""
    a = lambda v: np.average(v, weights=r["w"], axis=0)                  # noqa: E731
    s = np.sqrt(a(r["x2"]) * a(r["y2"]))
    return a(r["p"]) / s, np.quantile(a(r["pm"]), .95) / s


def pool(L):
    """One mean over the series, the spread between them estimated from the same series (A619's model with a single group)."""
    _, own, _, h = K.fit(np.array(L), ["own"] * len(L))
    return own[0], h["tau"]


def verdict(lo, hi):
    return "loss seen" if hi < 1 else "little lost" if lo > .8 else "less than a known disturbance" if lo > .7 else "cannot tell"


def table():
    """The series that are read, in the order of the frozen list."""
    t = pd.read_csv(LIST / "own_data.csv")
    return t[t.use.isin(["size", "hours"])].reset_index(drop=True)


def pools(t):
    same = t.collection == "same"
    return {"patients and comparison people collected alike (H622.1)": t.series[same], "of these, not read before": t.series[same & (t.seen == "no")], "all series": t.series}


def stage_power(a):
    D = pickle.load(open(OUT / "own_terms.pkl", "rb"))
    widen, t = json.load(open(Q.OUT / "gate.json"))["rhythm"]["widen"], table()
    with Pool(a.jobs) as p:
        L = dict(p.map(exchanged, list(D["size"].items()), chunksize=1))
    rows, rng = [], np.random.default_rng([SEED, 21])
    for acc, r in D["hours"].items():
        e = exchanged_hours(r, N_DRAWS, rng)
        sd = float(M.spread(e))
        L[acc] = np.array([[normal(v + np.log(x), sd) for x in LOSSES] for v in e])
    lim = {k: np.array([[K.own_limits(np.exp(l - l.max()), 1.0 if k in D["hours"] else widen) for l in d] for d in v]) for k, v in L.items()}      # draws x losses x (estimate, lower, upper)
    for s in t.itertuples():
        w, v = 1.0 if s.series in D["hours"] else widen, lim[s.series]
        sd = float(M.spread(v[:, 0, 0]))
        n = D["hours"][s.series]["persons"] if s.series in D["hours"] else tuple(int((D["size"][s.series]["case"] == b).sum()) for b in (True, False))
        g = agreement(D["size"][s.series]) if s.series in D["size"] else (np.nan, np.nan)
        readable = not g[0] <= g[1]
        rows.append(dict(series=s.series, disease=s.disease, tissue=s.tissue, cases=n[0], controls=n[1], use=s.use, collection=s.collection, seen=s.seen, agreement=g[0], agreement_sets_95=g[1], readable=readable, spread=sd, smallest_loss_80=1 - np.exp(-(K.Z95 * w + S.Z80) * sd) if readable else np.nan,
                         finds_30=np.mean(v[:, 2, 2] < 0), finds_20=np.mean(v[:, 1, 2] < 0), wrongly_lost=np.mean(v[:, 0, 2] < 0), little_if_unchanged=np.mean(v[:, 0, 1] > np.log(.8)), wrongly_little=np.mean(v[:, 1, 1] > np.log(.8))))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "own_power.csv", index=False)
    out = {}
    for name, use in pools(t).items():
        o = [[K.own_limits(pool([L[k][d, j] for k in use])[0], widen) for j in range(len(LOSSES))] for d in range(N_DRAWS)]
        o = np.array(o)
        out[name] = dict(series=len(use), spread=float(M.spread(o[:, 0, 0])), wrongly_lost=float(np.mean(o[:, 0, 2] < 0)), little_if_unchanged=float(np.mean(o[:, 0, 1] > np.log(.8))), finds_20=float(np.mean(o[:, 1, 2] < 0)), finds_30=float(np.mean(o[:, 2, 2] < 0)), wrongly_little=float(np.mean(o[:, 1, 1] > np.log(.8))))
    json.dump(out, open(OUT / "own_power.json", "w"), indent=1)
    pd.set_option("display.width", 260, "display.max_columns", 30)
    print(R.drop(columns=["use"]).round(2).to_string(index=False), "\n", json.dumps(out, indent=1))


# ---- scoring ---------------------------------------------------------------------------------------------------------------------------


def stage_score(a):
    D = pickle.load(open(OUT / "own_terms.pkl", "rb"))
    widen, t = json.load(open(Q.OUT / "gate.json"))["rhythm"]["widen"], table()
    P = pd.read_csv(OUT / "own_power.csv").set_index("series")
    L, rows = dict(zip(D["size"], S.likelihoods(list(D["size"].values()), "rhythm"))), []
    for s in t.itertuples():
        r = dict(series=s.series, claims=s.claims, disease=s.disease, tissue=s.tissue, cases=P.cases[s.series], controls=P.controls[s.series], hours="known" if s.use == "hours" else "not known", collection=s.collection, seen=s.seen)
        if s.use == "hours":
            d = D["hours"][s.series]
            g, rng = design(d), np.random.default_rng([SEED, 30, len(rows)])
            e, b = ratio(g.amplitudes(d["z"])), ratio(g.boot(d["z"], N_BOOT, rng))
            sd = float(M.spread(np.log(np.abs(b))))
            L[s.series] = normal(np.log(np.abs(e)), sd)
            null = np.array([ratio(g.amplitudes(d["z"], g.permuted(rng))) for _ in range(N_BOOT)])
            turn = np.quantile(np.angle(b / e), [.025, .975]) + np.angle(e)
            lim = np.exp(np.log(np.abs(e)) + np.array([0, -1, 1]) * K.Z95 * sd)
            r |= dict(hours_later=-T.hours_of(e), later_lower=-turn[1] * T.HOURS, later_upper=-turn[0] * T.HOURS, p_hour=(1 + np.sum(np.abs(np.angle(null)) >= abs(np.angle(e)))) / (1 + N_BOOT))
        else:
            lim = np.exp(K.own_limits(np.exp(L[s.series] - L[s.series].max()), widen))
        rows.append(r | dict(estimate=lim[0], lower=lim[1], upper=lim[2], verdict=verdict(lim[1], lim[2]) if P.readable[s.series] else "cannot tell", readable=P.readable[s.series], smallest_loss_80=P.smallest_loss_80[s.series], finds_30=P.finds_30[s.series]))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "own_series.csv", index=False)
    out, one = [], []
    for name, use in pools(t).items():
        p, tau = pool([L[k] for k in use])
        e = np.exp(K.own_limits(p, widen))
        single = [K.own_limits(pool([L[k] for k in use if k != j])[0], widen) for j in use]
        one += [dict(pool=name, without=j, **dict(zip(("estimate", "lower", "upper"), np.exp(v)))) for j, v in zip(use, single)]
        out.append(dict(pool=name, series=len(use), estimate=e[0], lower=e[1], upper=e[2], tau=tau, verdict=verdict(e[1], e[2]), lowest_lower_without_one=np.exp(min(v[1] for v in single)), highest_upper_without_one=np.exp(max(v[2] for v in single))))
    pd.DataFrame(out).to_csv(OUT / "own_pools.csv", index=False)
    pd.DataFrame(one).to_csv(OUT / "own_without_one.csv", index=False)
    other = other_patients(widen)
    pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_rows", 100)
    print(R.drop(columns=["claims", "tissue"]).round(2).to_string(index=False), "\n", pd.DataFrame(out).round(3).to_string(index=False), "\n", other.round(2).to_string(index=False))


def other_patients(widen):
    """H622.2: cohorts of A619 with the disease and tissue of a claim, without the claim's own."""
    R = Q.main_pool(pickle.load(open(Q.OUT / "terms.pkl", "rb")))
    L, names = S.likelihoods(R, "rhythm"), [r["name"] for r in R]
    h = K.fit(L, Q.disease_of(R))[3]
    c = pd.read_csv(LIST / "claims.csv", dtype=str).fillna("")
    rows = []
    for (d, cohorts), g in c[c.other_patients != ""].groupby(["disease_tissue", "other_patients"], sort=False):
        k = [names.index(v) for v in cohorts.split("; ") if v in names]
        if not k:
            continue
        e = np.exp(K.own_limits(K.disease(L[k], h["tau_weights"]), widen))
        rows.append(dict(disease_tissue=d, claims=len(g), changed=int((g.result != "unchanged").sum()), cohorts=len(k), cases=sum(int(R[i]["case"].sum()) for i in k), controls=sum(int((~R[i]["case"]).sum()) for i in k), estimate=e[0], lower=e[1], upper=e[2], verdict=verdict(e[1], e[2]), left_out="own cohorts" if any(g.own_data.str.contains("size")) else ""))
    T_ = pd.DataFrame(rows).sort_values(["disease_tissue", "claims"], ascending=[True, False])
    T_.to_csv(OUT / "other_patients.csv", index=False)
    return T_


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("terms", "power", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    Q.limit_threads(4)
    dict(terms=stage_terms, power=stage_power, score=stage_score)[a.stage](a)
