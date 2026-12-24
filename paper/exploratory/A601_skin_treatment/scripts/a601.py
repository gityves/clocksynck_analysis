"""A601 (registered in paper/docs/registered_experiments.md): does treating inflamed skin bring the clock and its outputs back together?

    python trials.py                       # the contrasts, from the metadata
    python a601.py same                    # patients deposited twice: ../output/same_patients.csv
    python a601.py score [--jobs 10]       # ../output/{terms.pkl,pooled,trials_read,tests}.csv
    python a601.py delay                   # H601.4: the lesion's delay before and after: ../output/delay.csv
"""
import argparse
import json
import pickle
import sys
import warnings
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A597_own_outputs/scripts"), str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[2] / "A347_inflamed_skin/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import trials as R  # noqa: E402
import ungated as U  # noqa: E402

A, K, ROOT = U.A, U.K, U.ROOT
OUT = HERE.parents[1] / "output"
SAME = .85                                                                             # as A597


def same():
    """Baseline lesions of every trial, new and of A585, correlated across trials."""
    from shared_samples import profiles
    L, _ = R.trials()
    old = sorted({c["bundle"] for c in K.TREATMENT if c["cls"] in R.WORKS})
    new = sorted({c["bundle"] for c in L})
    P = {b: profiles(b) for b in old + new}
    rows = []
    for a, b in combinations(old + new, 2):
        if b not in new:
            continue
        g = P[a].columns.intersection(P[b].columns)
        if len(g) < 1000:
            continue
        u, v = (P[k][g].to_numpy() for k in (a, b))
        u, v = ((w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True) for w in (u, v))
        r = u @ v.T / len(g)
        rows.append(dict(a=a, b=b, genes=len(g), n_a=len(u), n_b=len(v), top=float(r.max()), shared_a=int((r.max(1) > SAME).sum()), shared_b=int((r.max(0) > SAME).sum())))
    T = pd.DataFrame(rows).sort_values("top", ascending=False)
    T.to_csv(OUT / "same_patients.csv", index=False)
    print(T.head(25).round(3).to_string(index=False))


def left_out():
    t = pd.read_csv(OUT / "same_patients.csv")
    t = t[t.top > SAME]
    return set(t.b)                                                                    # b: always a new trial, the later one of the list


def ratio(R_, key):
    """log(after / before) over the resampled ("boot") or exchanged ("null") sums."""
    w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / max(r["s"].mean(), 1e-9) for r in R_])
    g = sum(k * r[f"p_{key}"].real for k, r in zip(w, R_)) / sum(k * r[f"s_{key}"] for k, r in zip(w, R_))
    return np.log(np.maximum(g[0], 1e-3) / np.maximum(g[1], 1e-3))


def summary(R_):
    P = U.pooled(R_)
    n = ratio(R_, "null")
    w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / max(r["s"].mean(), 1e-9) for r in R_])
    g = sum(k * r["p"].real for k, r in zip(w, R_)) / sum(k * r["s"] for k, r in zip(w, R_))[:, None]
    d = g[0] - g[1]                                                                    # programme and companions: after minus before
    return dict(trials=P["cohorts"], patients=P["n_case"], before=P["gain_control"], after=P["gain_case"], ratio=P["ratio"], lo=P["ratio_lo"], hi=P["ratio_hi"],
                p_up=(1 + np.sum(n >= np.log(max(P["ratio"], 1e-3)))) / (1 + len(n)), p_companion=(1 + np.sum(d[1:] >= d[0])) / len(d), shift_h=P["shift_h"],
                clock_variance=float(np.exp(np.average([np.log(max(r["s"][0], 1e-9) / max(r["s"][1], 1e-9)) for r in R_], weights=[r["n_case"] for r in R_]))))


def score(jobs):
    A._P.update(A.programmes())
    out = left_out()
    L = [c for c in R.trials()[0] if c["bundle"] not in out]
    print("left out:", sorted(out), "| contrasts:", len(L))
    T = {}
    for axes in (10, 0):
        U._T[:] = [("a601", c, p, axes) for c in L for p in ("shared", "tissue")]
        with Pool(jobs) as pl:
            T[axes] = [r for r in pl.map(U.terms, range(len(U._T)), chunksize=1) if r]
        A.log("axes", axes, len(T[axes]), "readings")
    pickle.dump(T, open(OUT / "terms.pkl", "wb"))
    late = {c["name"]: c["late"] for c in L}
    rows, each = [], []
    for axes, reading in ((10, "cell mix removed"), (0, "as measured")):
        first = [r | {"set": "A585"} for r in pickle.load(open(A.OUT / f"ungated_terms{'_axes10' if axes else ''}_treatment.pkl", "rb")) if r["cls"] in R.WORKS]
        for prog, what in (("shared", "shared outputs"), ("tissue", "skin's own outputs")):
            new = [r | {"kind": "drug" if ", drug" in r["name"] else "other"} for r in T[axes] if r["programme"] == prog and min(r["rel"]) >= A.MIN_REL and late[r["name"]]]
            old = [r for r in first if r["programme"] == prog and min(r["rel"]) >= A.MIN_REL and r["pool"]]
            for r in (r for r in T[axes] if r["programme"] == prog):
                each.append(dict(reading=reading, what=what, name=r["name"], cls=r["cls"], pooled=late[r["name"]] and min(r["rel"]) >= A.MIN_REL, rel_after=r["rel"][0], rel_before=r["rel"][1], **summary([r])))
            for label, S in (("psoriasis, drugs that work (H601.1 / H601.2)", [r for r in new if r["cls"] == "psoriasis" and r["kind"] == "drug"]), ("atopic dermatitis and hidradenitis, drugs that work (H601.3)", [r for r in new if r["cls"] != "psoriasis" and r["kind"] == "drug"]),
                             ("other arms: placebo, vehicle, weaker drugs", [r for r in new if r["kind"] == "other"]), ("first set (A585), psoriasis, drugs", [r for r in old if r["cls"] == "psoriasis" and r["kind"] == "drug"]),
                             ("both sets, psoriasis, drugs", [r for r in old + new if r["cls"] == "psoriasis" and r["kind"] == "drug"]), ("both sets, all skin, drugs", [r for r in old + new if r["kind"] == "drug"]), ("both sets, all skin, placebo and weaker drugs", [r for r in old + new if r["kind"] != "drug"])):
                if S:
                    rows.append(dict(reading=reading, what=what, set=label, **summary(S)))
    Q, E = pd.DataFrame(rows), pd.DataFrame(each)
    Q.to_csv(OUT / "pooled.csv", index=False)
    E.to_csv(OUT / "trials_read.csv", index=False)
    pd.set_option("display.width", 240, "display.max_colwidth", 62)
    print(Q.round(3).to_string(index=False))
    print(E[E.what == "shared outputs"].round(2).to_string(index=False))


def uninvolved(jobs):
    """Descriptive: the same patients' lesion before and after treatment, both against their uninvolved skin at baseline."""
    A._P.update(A.programmes())
    out = left_out()
    known = {"tx_skin_gse117468": ("week 12", "~placebo"), "tx_skin_gse201827": ("week 12", "secukinumab"), "tx_skin_gse252029": ("week 24", None), "tx_skin_gse268958": ("week 12", None), "tx_skin_gse53552": ("day 43", "~placebo"), "tx_skin_gse85034": ("week 16", None)}
    L = []
    for b, cls, drug, is_after in [*[(b, "psoriasis", d, (lambda m, t=t: (m.timepoint == t).to_numpy())) for b, (t, d) in known.items()],
                                   *[(c["bundle"], c["cls"], R.WORKS[c["cls"]], (lambda m, w=c["visit"]: np.isclose(pd.to_numeric(m.week, errors="coerce"), w))) for c in R.trials()[0] if c["late"] and c["kind"] == "drug" and c["bundle"] not in out]]:
        m = R.meta(b)
        a = np.ones(len(m), bool) if drug is None else m.treatment.astype(str).str.contains(drug.lstrip("~").replace("(", "(?:"), case=False, regex=True).to_numpy() ^ drug.startswith("~")
        base = m.timepoint.isin(["baseline", "m0"]).to_numpy()
        sick, own = (m.tissue == "skin lesional").to_numpy(), (m.tissue == "skin uninvolved").to_numpy()
        k = [set(m.person[v]) for v in (a & sick & base, a & sick & is_after(m), a & own & base)]
        who = set.intersection(*k)
        if len(who) < R.MIN_PERSONS:
            print(b, "no", [len(v) for v in k])
            continue
        g = lambda f: (lambda m, f=f, who=who: (m.person.isin(who) & f(m)).to_numpy())          # noqa: E731
        ctrl = g(lambda m: (m.tissue == "skin uninvolved") & m.timepoint.isin(["baseline", "m0"]))
        for when, f in (("before", lambda m: (m.tissue == "skin lesional") & m.timepoint.isin(["baseline", "m0"])), ("after", lambda m, h=is_after: (m.tissue == "skin lesional") & h(m))):
            L.append(K.TX(f"{b} {when}", cls, b, dict(case=g(f), control=ctrl), when, gtex=K.SKIN))
    rows = []
    for axes, reading in ((10, "cell mix removed"), (0, "as measured")):
        U._T[:] = [("a601", c, p, axes) for c in L for p in ("shared", "tissue")]
        with Pool(jobs) as pl:
            T = [r for r in pl.map(U.terms, range(len(U._T)), chunksize=1) if r]
        for prog, what in (("shared", "shared outputs"), ("tissue", "skin's own outputs")):
            ok = {}
            for r in T:
                if r["programme"] == prog and min(r["rel"]) >= A.MIN_REL:
                    ok.setdefault(r["name"].split()[0], {})[r["kind"]] = r
            for cls in ("psoriasis", "atopic dermatitis"):
                both = [v for v in ok.values() if len(v) == 2 and v["before"]["cls"] == cls]
                for when in ("before", "after"):
                    if both:
                        P = U.pooled([v[when] for v in both])
                        rows.append(dict(reading=reading, what=what, cls=cls, lesion=when, trials=P["cohorts"], patients=P["n_case"], uninvolved=P["gain_control"], lesion_gain=P["gain_case"], ratio=P["ratio"], lo=P["ratio_lo"], hi=P["ratio_hi"]))
    Q = pd.DataFrame(rows)
    Q.to_csv(OUT / "uninvolved.csv", index=False)
    pd.set_option("display.width", 220)
    print(Q.round(3).to_string(index=False))


def delay():
    """Lesion against uninvolved skin of the same visit, before and after, estimator of A347 (pooled angle of the noise-corrected correlation)."""
    import a347 as G
    names = [b for b in sorted({c["bundle"] for c in R.trials()[0]}) if b not in left_out()]
    rng, rows, Z = np.random.default_rng([601, 4]), [], {}
    for b in names:
        m = R.meta(b)
        wk, late = R.visit(m)
        m = m[m.treatment.astype(str).str.contains(R.WORKS[json.loads((ROOT / b / "bundle.json").read_text())["cls"]], case=False, regex=True)]
        w = pd.to_numeric(m.week, errors="coerce")
        for when, k in (("before", w == 0), ("after", np.isclose(w, wk))):
            s = m[k & m.tissue.isin(["skin lesional", "skin uninvolved"])].drop_duplicates(["person", "tissue"])
            t = s.pivot(index="person", columns="tissue", values="sample").dropna()
            if len(t) >= R.MIN_PERSONS and t.shape[1] == 2:
                Z[b, when] = t
    both = [b for b in names if (b, "before") in Z and (b, "after") in Z]
    print("trials with uninvolved skin at both visits:", {b: (len(Z[b, "before"]), len(Z[b, "after"])) for b in both})
    if not both:
        return

    for ro, wf in G.READOUTS.items():
        for when in ("before", "after"):
            pairs = {}
            for b in both:
                x, kind = pd.read_parquet(ROOT / b / "expr.parquet"), json.loads((ROOT / b / "bundle.json").read_text())["kind"]
                x.index = x.index.astype(str)
                x = x.loc[:, ~x.columns.duplicated()]
                counts = kind == "counts"
                if counts:
                    x = x.assign(depth=x.sum(axis=1))
                elif kind == "tpm":
                    x = np.log(x + 1)
                else:
                    x = x * np.log(2)
                g = [v for v in wf.genes if v in x and x[v].notna().all()]
                t = Z[b, when]
                pairs[b] = G.complex_pairs(x.loc[t["skin lesional"]].reset_index(drop=True), x.loc[t["skin uninvolved"]].reset_index(drop=True), counts, wf.drop([v for v in wf.genes if v not in g]) if len(g) < len(wf.genes) else wf)
            n = {b: len(pairs[b][0]) for b in both}
            est = np.angle(sum(n[b] * G.ccorr_draws(*pairs[b], np.zeros((1, n[b]), bool))[0] for b in both)) * 12 / np.pi
            boot = []
            for _ in range(2000):
                z = 0
                for b in both:
                    i = rng.integers(0, n[b], n[b])
                    p = [np.asarray(v)[i] for v in pairs[b]]
                    z += n[b] * G.ccorr_draws(*p, np.zeros((1, n[b]), bool))[0]
                boot.append(np.angle(z / np.exp(1j * est * np.pi / 12)) * 12 / np.pi + est)
            rows.append(dict(readout=ro, when=when, trials=len(both), patients=sum(n.values()), delay_h=est, lo=np.quantile(boot, .025), hi=np.quantile(boot, .975)))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "delay.csv", index=False)
    print(T.round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("same", "score", "uninvolved", "delay"))
    ap.add_argument("--jobs", type=int, default=10)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    OUT.mkdir(exist_ok=True)
    {"same": same, "score": lambda: score(a.jobs), "uninvolved": lambda: uninvolved(a.jobs), "delay": delay}[a.stage]()
