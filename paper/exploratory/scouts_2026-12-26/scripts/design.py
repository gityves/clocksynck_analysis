"""What does it take to show a disturbed clock in patients? Design calculation (2026-12-26, not registered: losses are planted, no disease is compared with its controls).

    python design.py patients     # ../output/{patients,patients_needed}.csv: people per group in the biopsies of A619 (hours not known), groups exchanged
    python design.py living       # ../output/{living,daily_share}.csv: hour not recorded / hour recorded / every person followed over the day, healthy living tissue
    python design.py donors       # ../output/{donors,body_time}.csv: one sample per person in organs after death, and the share of the reading that follows the person's body time (GTEx,
                                  # sudden deaths; aggregates per organ)
    python design.py real         # ../output/real_changes.csv: real changes of rhythm in living people, read with and without the hours
    python design.py translate    # ../output/conditions.csv: limits of A619 as losses of the daily rhythm itself; pairs needed for a delay

A loss is found if its one-sided 95 % limit excludes no loss; needed: people per group that find it in 80 % of draws. Not known hours: size of the shared rhythm
(A619, limits widened by 1.16). Recorded hours: daily amplitude of clock genes and outputs together against the hour."""
from __future__ import annotations

import pickle
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
OUT = HERE.parents[1] / "output"
sys.path[:0] = [str(EXP / "A619_sharper_reading/scripts")]
import a619 as Q  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

M, K, C = Q.M, Q.K, Q.C
W, SEED, WIDEN, Z95 = 2 * np.pi / 24, 20261226, 1.16, 1.645
SHARE = 0.64                                                             # of what clock genes and outputs share between persons, what follows the clock of the person's other organs: body_time.csv, 8 to 18 h, median of 13 organs
reads = lambda kept, share=SHARE: np.sqrt(1 - share * (1 - kept**2))     # noqa: E731  size read without hours when the daily rhythm keeps `kept` and the rest stays
truth = lambda size, share=SHARE: np.sqrt(np.clip(1 - (1 - np.minimum(size, 1) ** 2) / share, 0, 1))      # noqa: E731  the inverse
SERIES = {"fat": ("adipose_t2d_gse104674", "lean healthy"), "muscle": ("muscle_gse108539", None), "dermis": ("skin_dermis_gse205155", None),
          "epidermis": ("skin_epidermis_gse205155", None), "sun-protected skin": ("skin_photoexposed_gse326530", "photoprotected")}
_S: list = []


# ---- readings --------------------------------------------------------------------------------------------------------------------------


def centred(v, *groups):
    return np.concatenate([v[k] - v[k].mean(0) for k in groups])


def size(s, k1, k0, rng, kept=1.0):
    """(estimate, lower, upper), log size of the shared rhythm of rows k1 against k0. kept: the cases keep this share of all that clock genes and outputs share."""
    n1, n0 = len(k1), len(k0)
    case = np.arange(n1 + n0) < n1
    f = np.where(case, n1 / (n1 - 1), n0 / (n0 - 1))
    x, y, xm = (centred(s[c], k1, k0) for c in ("x", "y", "xm"))
    x2, y2 = np.abs(x) ** 2 * f, np.abs(y) ** 2 * f
    p, q = (y * np.conj(x)).real * f, x2 - (np.abs(xm) ** 2).mean(1) * f
    return limits(dict(p=p, q=q, x2=x2, y2=y2, pm=(y[:, None] * np.conj(xm)).real * f[:, None], design="groups"), case, None, rng, kept)


def limits(r, case, unit, rng, *kept):
    """A619's reading of one cohort from its per-sample terms, a loss planted as in its power study; one row per value of `kept`."""
    r = r | dict(w=np.ones(len(case)))
    B = M.resample(case, np.zeros(len(case), int), unit, rng, 200)[0]
    P, V = max(r["p"].mean(), 0), max(r["q"].mean(), 0)
    out = []
    for v in kept:
        share = np.where(case, 1 - v**2, 0) * r["x2"] / r["x2"].mean()
        z = dict(p=r["p"] - share * P, x2=r["x2"] - share * V, y2=r["y2"] - share * min(P * P / max(V, 1e-9), .9 * r["y2"].mean()))
        L = K.likelihood(**Q.moments(r, case, B, "rhythm", **z))
        out.append(K.own_limits(np.exp(L - L.max()), WIDEN))
    return np.array(out if len(kept) > 1 else out[0])


def amplitude(u, hour):
    """Daily amplitude (complex) of a group with one sample per person, and the errors of its log and of its hour."""
    D = np.c_[np.ones(len(hour)), np.exp(1j * W * hour)]
    H = np.linalg.pinv(D)
    b = H @ u
    r = H[1] * (u - D @ b) * np.exp(-1j * np.angle(b[1])) * np.sqrt(len(hour) / (len(hour) - 2))
    return b[1], np.sqrt((r.real**2).sum()) / abs(b[1]), np.sqrt((r.imag**2).sum()) / abs(b[1]) / W


def against_hours(u1, h1, u0, h0):
    """log ratio of the amplitudes and its error, hours later and their error."""
    (a, r1, t1), (b, r0, t0) = amplitude(u1, h1), amplitude(u0, h0)
    return np.log(abs(a / b)), np.hypot(r1, r0), -np.angle(a / b) / W, np.hypot(t1, t0)


def needed(n, found, power=.8):
    """People at which `found` reaches `power`, between the sizes tried on a log scale."""
    v, n = np.maximum.accumulate(np.asarray(found, float)), np.asarray(n, float)
    j = np.flatnonzero(v >= power)
    if not len(j):
        return np.inf
    j = j[0]
    return n[0] if j == 0 else float(np.exp(np.interp(power, v[j - 1:j + 1], np.log(n[j - 1:j + 1]))))


def quiet():
    warnings.filterwarnings("ignore")
    Q.limit_threads(1)


# ---- patients ---------------------------------------------------------------------------------------------------------------------------

LOSS = {"weaker_30": reads(.7), "halved": reads(.5), "weaker_30_in_full": .7, "halved_in_full": .5}      # what is planted, on the scale of the reading


def patients_one(job):
    i, n = job
    quiet()
    R = _S[i]
    rng = np.random.default_rng([SEED, 9, i, n])
    pairs = R["design"] == "pairs"
    both = np.array([np.flatnonzero(R["unit"] == u)[:2] for u in np.unique(R["unit"]) if (R["unit"] == u).sum() == 2]) if pairs else None
    o = []
    for _ in range(100):
        k = rng.permuted(both[rng.integers(0, len(both), n)], axis=1).T.ravel() if pairs else rng.integers(0, len(R["case"]), 2 * n)
        r = {c: R[c][k].astype(float) for c in ("p", "q", "x2", "y2", "pm")} | dict(design=R["design"])
        o.append(limits(r, np.arange(2 * n) < n, np.tile(np.arange(n), 2) if pairs else None, rng, 1, *LOSS.values()))
    o = np.array(o)
    return dict(cohort=R["name"], design=R["design"], people=len(R["case"]) // (2 if pairs else 1), n=n, false=np.mean(o[:, 0, 2] < 0), excludes_halved=np.mean(o[:, 0, 1] > np.log(reads(.5))), **{k: np.mean(o[:, j + 1, 2] < 0) for j, k in enumerate(LOSS)})


def patients():
    for r in Q.main_pool(pickle.load(open(Q.OUT / "terms.pkl", "rb"))):
        a = lambda v: np.average(v, weights=r["w"], axis=0)               # noqa: E731
        if len(r["case"]) >= 30 and a(r["p"]) > np.quantile(a(r["pm"]), .95):      # a rhythm beyond matched gene sets
            _S.append(r)
    with Pool(6) as p:
        T = pd.DataFrame(p.map(patients_one, [(i, n) for i in range(len(_S)) for n in (10, 15, 20, 30, 40, 60, 80, 120, 160, 240, 400, 600)], chunksize=2))
    T.to_csv(OUT / "patients.csv", index=False)
    c = pd.read_csv(Q.OUT / "cohorts.csv").query("measure == 'size of the shared rhythm'").set_index("cohort")
    N = pd.DataFrame([dict(cohort=k, design=g.design.iloc[0], per_group=2 / (1 / c.cases[k] + 1 / c.controls[k]), **{v: needed(g.n, g[v]) for v in (*LOSS, "excludes_halved")}) for k, g in T.groupby("cohort")])
    N.to_csv(OUT / "patients_needed.csv", index=False)
    print("wrongly called a loss:", round(T.false.mean(), 3), "\n", N.replace(np.inf, 1e6).groupby("design").quantile([.25, .5, .75], numeric_only=True).round(0).to_string())


# ---- healthy living tissue, several samples per person ---------------------------------------------------------------------------------------


def state(X, labels, seed, **kw):
    r = Q.sample_terms(X, labels, 200, seed, keep=True, **kw)
    s = {k: r[k] for k in ("x", "y", "xm")}
    return s | dict(u=sum(s[k] / np.sqrt(np.mean(np.abs(s[k]) ** 2)) for k in ("x", "y")))


def living_series():
    sys.path.append(str(EXP / "A592_mouse_disease/scripts"))
    import a592 as H
    for i, (name, (bundle, arm)) in enumerate(SERIES.items()):
        x, m, kind = H.expression("human", bundle)
        k = m.hour.notna().to_numpy() & ((m.arm == arm).to_numpy() if arm else True)
        X = H.build(x[k], kind)
        X.y = X.y.reset_index(drop=True)
        s = state(X, np.zeros(k.sum(), int).astype(str), (SEED, 2, i)) | dict(name=name, hour=m.hour[k].to_numpy(float) % 24, person=pd.factorize(m.person[k])[0])
        e = np.exp(1j * W * s["hour"])
        s["each"] = np.array([[(np.linalg.pinv(np.c_[np.ones((k := s["person"] == p).sum()), e[k]]) @ s[c][k])[1] for c in ("x", "y", "u")] for p in range(s["person"].max() + 1)])
        s["own"] = {c: s["each"][s["person"], j] * e for j, c in enumerate(("x", "y", "u"))}      # every person's own daily curve
        yield s


def living_one(job):
    i, window, n, kept = job
    quiet()
    s = _S[i]
    pool = np.arange(len(s["hour"])) if window == "whole day" else np.flatnonzero((s["hour"] >= 8) & (s["hour"] < 18))
    if len(pool) < 24:
        return None
    rng = np.random.default_rng([SEED, 88, i, n, window == "whole day", int(100 * kept)])
    c = {k: s[k] - (1 - kept) * s["own"][k] for k in ("x", "y", "u")}
    o = []
    for _ in range(400):
        k1, k0 = rng.choice(pool, n), rng.choice(pool, n)
        v = {k: np.r_[c[k][k1], s[k][k0]] for k in ("x", "y")} | dict(xm=np.r_[s["xm"][k1], s["xm"][k0]])
        a = size(v, np.arange(n), np.arange(n, 2 * n), rng)
        t = against_hours(c["u"][k1], s["hour"][k1], s["u"][k0], s["hour"][k0])
        o.append((a[0], a[2] < 0, t[0], t[0] + Z95 * t[1] < 0))
    o = np.array(o, float)
    return dict(tissue=s["name"], window=window, kept=kept, n=n, read_unknown=np.exp(np.median(o[:, 0])), found_unknown=o[:, 1].mean(), read_recorded=np.exp(np.median(o[:, 2])), found_recorded=o[:, 3].mean())


def followed(s, kept, rng):
    """People per group if every one is sampled over the day: the better of two t tests, on the logs of the persons' own amplitudes or on the group's mean curve."""
    A = s["each"][:, 2]
    l, ns, best = np.log(np.abs(A)), np.arange(3, 121), []
    for n in ns:
        i, j = rng.integers(0, len(A), (2, 4000, n))
        q = stats.t.ppf(.95, 2 * n - 2)
        a, b = l[i] + np.log(kept), l[j]
        own = np.mean(a.mean(1) - b.mean(1) + q * np.sqrt((a.var(1, ddof=1) + b.var(1, ddof=1)) / n) < 0)
        a, b = kept * A[i], A[j]
        e = lambda v: ((v - v.mean(1, keepdims=True)) * np.exp(-1j * np.angle(v.mean(1)))[:, None]).real / np.abs(v.mean(1))[:, None]      # noqa: E731
        mean = np.mean(np.log(np.abs(a.mean(1) / b.mean(1))) + q * np.sqrt(((e(a) ** 2).sum(1) + (e(b) ** 2).sum(1)) / n / (n - 1)) < 0)
        best.append((own, mean))
    return min(needed(ns, v) for v in zip(*best))


def daily_share(s):
    """Share of what clock genes and outputs have in common that is a daily curve (24 h along both axes and 12 h); what noise alone gives to a fit is taken off."""
    e, G = np.exp(1j * W * s["hour"]), np.eye(s["person"].max() + 1)[s["person"]].astype(complex)
    proj = lambda X: X @ np.linalg.pinv(X)                                # noqa: E731
    cov = lambda P: ((s["y"] - P @ s["y"]) @ np.conj(s["x"] - P @ s["x"])).real      # noqa: E731
    n, k, out = len(e), G.shape[1], {}
    for name, X in {"common curve": np.c_[G, e, 1 / e, e**2, e**-2], "own curves": np.c_[G, G * e[:, None], G / e[:, None], e**2, e**-2]}.items():
        r = np.linalg.matrix_rank(X)
        if n - r >= 8:
            left = cov(proj(X)) / (n - r)
            daily = cov(proj(G)) - left * (n - k)
            out[name] = daily / (daily + (n - k) * left)
    return dict(tissue=s["name"], people=k, samples=n, **out)


def living():
    Q.O.training()
    _S[:] = living_series()
    pd.DataFrame([daily_share(s) for s in _S]).to_csv(OUT / "daily_share.csv", index=False)
    with Pool(6) as p:
        T = pd.DataFrame([r for r in p.map(living_one, [(i, w, n, v) for i in range(len(_S)) for w in ("whole day", "8 to 18 h") for n in (8, 10, 15, 20, 30, 40, 60, 80, 120, 160, 240, 320, 480) for v in (1, .7, .5)], chunksize=1) if r])
    T.to_csv(OUT / "living_draws.csv", index=False)
    rows = []
    for (t, w, v), g in T[T.kept < 1].groupby(["tissue", "window", "kept"], sort=False):
        s = next(s for s in _S if s["name"] == t)
        per = len(s["hour"]) / len(s["each"])
        f = followed(s, v, np.random.default_rng([SEED, 90, int(100 * v)])) if w == "whole day" else np.nan
        rows.append(dict(tissue=t, people_in_series=len(s["each"]), window=w, loss=round(1 - v, 1), hour_not_recorded=needed(g.n, g.found_unknown), hour_recorded=needed(g.n, g.found_recorded), read_without_hours=g.read_unknown[g.n >= 160].median(), followed_people=f, biopsies_each=per, followed_biopsies=f * per))
    R = pd.DataFrame(rows).sort_values(["loss", "window"])
    R.to_csv(OUT / "living.csv", index=False)
    print("wrongly called a loss, hour not recorded / recorded:", T[T.kept == 1][["found_unknown", "found_recorded"]].mean().round(3).to_list(), "\n", R.round(2).to_string(index=False), "\n", pd.read_csv(OUT / "daily_share.csv").round(2).to_string(index=False))


# ---- organs after death, one sample per person -----------------------------------------------------------------------------------------------


def donors_read(j):
    quiet()
    t, X, hour, fold, body = _S[j]
    s = state(X, np.zeros(len(hour), int).astype(str), (SEED, 1, j), without=Q._D["without"], fold=fold)
    return s | dict(name=t, body=body, hour=hour, a=(np.linalg.pinv(np.c_[np.ones(len(hour)), np.exp(1j * W * hour)]) @ s["u"])[1])


def body_time(s):
    """Share of what clock genes and outputs of an organ share between persons that follows the clock state of the same person's other organs (other libraries), or the recorded hour."""
    for window in ("whole day", "8 to 18 h"):
        k = np.isfinite(s["body"]) & ((window == "whole day") | ((s["hour"] >= 8) & (s["hour"] < 18)))
        if k.sum() < 40:
            continue
        c = lambda v: v[k] - v[k].mean()                                  # noqa: E731
        x, y, e = c(s["x"]), c(s["y"]), np.exp(1j * W * s["hour"])
        out = dict(organ=s["name"], window=window, people=int(k.sum()))
        for name, v in (("body_time", s["body"]), ("recorded_hour", e)):
            Z = np.c_[c(v), c(np.conj(v))]
            B = np.linalg.pinv(Z)
            left = ((y - Z @ (B @ y)) @ np.conj(x - Z @ (B @ x))).real * (k.sum() - 1) / (k.sum() - 3)
            out[name] = 1 - left / (y @ np.conj(x)).real
        yield out


def donors_one(job):
    i, window, n = job
    quiet()
    s = _S[i]
    pool = np.arange(len(s["hour"])) if window == "whole day" else np.flatnonzero((s["hour"] >= 8) & (s["hour"] < 18))
    if len(pool) < 25:
        return None
    rng = np.random.default_rng([SEED, 7, i, n, window == "whole day"])
    e, o = np.exp(1j * W * s["hour"]), []
    late = s["u"] + (np.exp(-1j * W * 1.5) - 1) * s["a"] * e
    for _ in range(100):
        k1, k0 = rng.choice(pool, n), rng.choice(pool, n)
        t = against_hours(.7 * s["u"][k1], s["hour"][k1], s["u"][k0], s["hour"][k0])      # the most that hours can give: scatter shrinks with the rhythm
        d = against_hours(late[k1], s["hour"][k1], s["u"][k0], s["hour"][k0])
        o.append((size(s, k1, k0, rng, .7)[2] < 0, t[0] + Z95 * t[1] < 0, d[2] > 1.96 * d[3]))
    return dict(organ=s["name"], window=window, people=len(pool), n=n, **dict(zip(("weaker_unknown", "weaker_recorded", "late_recorded"), np.mean(o, 0))))


def donors():
    from common import gtex
    T = Q.O.training()
    pb, don = gtex.load(tissues=M.ORGANS, hardy=(1, 2), genes="all", depth="library_size", require_tod=True)
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    f, Q._D["without"] = Q.folds(don.index)
    for t, r in pb.groupby("compartment"):
        r = r.set_index("donor")
        X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.index, ["age", "male", "ischaemic_h"]])
        X.y = X.y.reset_index(drop=True)
        other = {q: complex(*h) for q, h in zip(T.person[T.tissue == t], T.H[T.tissue == t])}
        _S.append((t, X, don.tod.loc[r.index].to_numpy(float), np.array([f[str(d)] for d in r.index]), np.array([other.get(str(d), np.nan) for d in r.index], complex)))
    with Pool(6) as p:
        S = p.map(donors_read, range(len(_S)), chunksize=1)
    _S[:] = S
    B = pd.DataFrame([r for s in _S for r in body_time(s)])
    B.to_csv(OUT / "body_time.csv", index=False)
    print(B.groupby("window")[["body_time", "recorded_hour"]].describe().T.round(2).to_string())
    with Pool(6) as p:
        T = pd.DataFrame([r for r in p.map(donors_one, [(i, w, n) for i in range(len(_S)) for w in ("whole day", "8 to 18 h") for n in (10, 15, 20, 30, 40, 60, 80, 120, 160, 240)], chunksize=2) if r])
    R = pd.DataFrame([dict(organ=o, window=w, people=g.people.iloc[0], **{c: needed(g.n, g[c]) for c in ("weaker_unknown", "weaker_recorded", "late_recorded")}) for (o, w), g in T.groupby(["organ", "window"])])
    R.to_csv(OUT / "donors.csv", index=False)
    print(R.replace(np.inf, 1e6).groupby("window").quantile([.25, .5, .75], numeric_only=True).round(0).to_string())


# ---- real changes ----------------------------------------------------------------------------------------------------------------------------


def real_contrasts():
    sys.path[:0] = [str(EXP / f"{d}/scripts") for d in ("A587_human_misalignment", "A582_disease_outputs", "A257_nightshift_muscle", "A592_mouse_disease")]
    import a582 as A
    import a592 as H
    from bundle import ROOT
    from compute_a257 import load
    m, y = load()
    yield "night work, muscle", C.Expression.from_log2(y / np.log(2.0)), m.pm.to_numpy(float) * 12 + 7, m.subjectid.astype(str).to_numpy(), (m.cond == "mis").to_numpy()
    m = pd.read_csv(ROOT / "tx_beh_gse129843/meta.csv", dtype={"sample": str, "person": str})
    yield "meals within 8 h, muscle", A.expression("tx_beh_gse129843", m["sample"]), m.clock_time.to_numpy(float), m.person.to_numpy(), (m.feeding == "TRF").to_numpy()
    for name, b, a1, a0 in (("type 2 diabetes, fat", "adipose_t2d_gse104674", "T2D", "lean healthy"), ("sun-exposed against protected skin", "skin_photoexposed_gse326530", "photoexposed", "photoprotected"),
                            ("type 2 diabetes, cultured muscle cells", "myotube_t2d_gse182117", "T2D_CTL", "NGT_CTL"), ("palmitate, cultured muscle cells", "myotube_palmitate_gse205677", "NGT_PAL", "NGT_CTL")):
        x, m, kind = H.expression("human", b)
        k = (m.arm.isin([a1, a0]) & m.hour.notna()).to_numpy()
        yield name, H.build(x[k], kind), m.hour[k].to_numpy(float), m.person[k].astype(str).to_numpy(), (m.arm[k] == a1).to_numpy()


def real():
    Q.O.training()
    rows = []
    for i, (name, X, hour, person, case) in enumerate(real_contrasts()):
        X.y = X.y.reset_index(drop=True)
        s = state(X, case.astype(str), (SEED, 5, i))
        e, unit = np.exp(1j * W * hour), np.array([f"{p}|{c}" for p, c in zip(person, case)])

        def read(*groups):
            P, a = [], []
            for k in groups:
                x, y = (s[c][k] - s[c][k].mean() for c in ("x", "y"))
                P.append(max((y @ np.conj(x)).real / (len(k) - 1), 1e-9))
                g = pd.factorize(unit[k])[0]
                D = np.c_[np.eye(g.max() + 1)[g].astype(complex), e[k]]
                a.append(abs((np.linalg.pinv(D if len(set(hour)) == 2 else np.c_[D, 1 / e[k]]) @ s["x"][k])[g.max() + 1]))
            return np.sqrt(P[0] / P[1]), a[0] / a[1]

        rng = np.random.default_rng([SEED, 6, i])
        ids = [np.unique(person[case == v]) for v in (True, False)]
        same = len(np.intersect1d(*ids)) > 0
        where = {(p, v): np.flatnonzero((person == p) & (case == v)) for v, p_ in zip((True, False), ids) for p in p_}
        boot = []
        for _ in range(1000):
            d = [rng.choice(np.intersect1d(*ids), len(ids[0]))] * 2 if same else [rng.choice(p, len(p)) for p in ids]
            boot.append(read(*(np.concatenate([where[p, v] for p in q]) for q, v in zip(d, (True, False)))))
        o, (lo, hi) = read(np.flatnonzero(case), np.flatnonzero(~case)), np.quantile(boot, [.05, .95], 0)
        rows.append(dict(change=name, people=f"{len(ids[0])} / {len(ids[1])}", samples=len(case), **{f"{k}{q}": v[j] for j, k in enumerate(("without_hours", "with_hours")) for q, v in (("", o), ("_lower", lo), ("_upper", hi))}))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "real_changes.csv", index=False)
    print(T.round(2).to_string(index=False))


# ---- limits of A619 as losses of the daily rhythm ------------------------------------------------------------------------------------------------


def translate():
    T = pd.read_csv(Q.OUT / "table.csv")
    T = T[T.lower.notna()][["disease", "verdict", "estimate", "lower", "upper", "cases", "controls"]]
    B = pd.read_csv(OUT / "body_time.csv").query("window == '8 to 18 h'").body_time
    print("share of the body's time, organs at 8 to 18 h: median %.2f, %.2f to %.2f" % (B.median(), B.min(), B.max()))
    for name, v in (("loss_left", SHARE), ("loss_left_smallest_share", B.min()), ("loss_left_largest_share", B.max())):
        T[name] = 1 - truth(T.lower, v)
        print(f"{name}: of {len(T)} conditions, a loss is excluded above", {f"{x} %": int((T[name] < x / 100).sum()) for x in (20, 30, 50)}, "| a loss of 30 % reads", round(reads(.7, v), 2), ", a halving", round(reads(.5, v), 2))
    T.to_csv(OUT / "conditions.csv", index=False)
    print(T.sort_values("loss_left").head(26)[["disease", "lower", "loss_left", "loss_left_smallest_share", "loss_left_largest_share"]].round(3).to_string(index=False))
    m = pd.read_csv(Q.OUT / "tests.csv").iloc[0]
    print("mean over diseases", {k: round(float(truth(m[k])), 2) for k in ("mean", "lower", "upper")}, "| claims' own data (A622)", {k: round(float(truth(k)), 2) for k in (.89, .77, .98)}, "| limits 0.80, 0.70 ->", [round(float(truth(k)), 2) for k in (.8, .7)])
    d = pd.read_csv(EXP / "A623_delay_replication/output/delay.csv").iloc[0]
    e = pd.read_csv(EXP / "A254_paired_lesions/output/score_datasets.csv")
    P = pd.DataFrame([dict(lesion="psoriasis (PSORT)", pairs=d.patients, error=(d.hi95 - d.lo95) / 3.92), *(dict(lesion=r.disease, pairs=r.pairs, error=(r.hi90 - r.lo90) / 3.29) for r in e.itertuples())])
    P["per_pair"] = P.error * np.sqrt(P.pairs)
    P["patients_for_1.5_h"] = (P.per_pair * (1.96 + .8416) / 1.5) ** 2
    P.to_csv(OUT / "delay_pairs.csv", index=False)
    print(P.round(2).to_string(index=False))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore")
    pd.set_option("display.width", 230, "display.max_columns", 30)
    {f.__name__: f for f in (patients, living, donors, real, translate)}[sys.argv[1]]()
