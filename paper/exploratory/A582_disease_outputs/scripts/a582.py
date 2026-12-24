"""A582 (registered in paper/docs/registered_experiments.md): in disease, do output genes still follow their own tissue's clock?

    python a582.py score --jobs 12 [--set first]     # contrasts of contrasts.py (set "first": CONTRASTS, "second": SECOND)
    python a582.py pool                               # pooled tests over both sets
    ... --axes 10                                     # follow-up: main expression axes (cell mix) removed; files *_axes10
Outputs (`../output/`): contrasts_<set>.csv (one row per contrast and programme), companions_<set>.npz (changes of the 200 companions),
pooled.csv, readable.csv.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync._core import arms  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS, Waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_PERM, N_BOOT = 582, 200, 2000, 2000
MIN_GENES, MIN_CLOCK, MIN_REL = 30, 10, 0.3
SETS = dict(first=(K.CONTRASTS, 0), second=(K.SECOND, 200), treatment=(K.TREATMENT, 400), response=(K.RESPONSE, 600),     # A585
            cancer=(K.CANCER, 800), cancer2=(K.CANCER2, 900),     # A586
            alzheimer=(K.ALZHEIMER, 1000), third=(K.THIRD, 1100), fibrosis=(K.FIBROSIS, 1200))     # A589, A591, A596


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def expression(bundle: str, samples) -> C.Expression:
    d = ROOT / bundle
    x, kind = pd.read_parquet(d / "expr.parquet"), json.loads((d / "bundle.json").read_text())["kind"]
    x.index = x.index.astype(str)
    x = x.loc[[str(s) for s in samples]]
    x = x.loc[:, x.notna().all(axis=0)]
    if kind == "counts":
        return C.Expression.from_counts(x, min_cpm=5)
    if kind == "tpm":
        return C.Expression.from_tpm(x)
    if not (d / "level.csv").exists():
        return C.Expression.from_log2(x)
    level = pd.read_csv(d / "level.csv", index_col=0).iloc[:, 0]      # log ratios: absolute level (CPM) from a sequenced cohort of the tissue
    x = x.loc[:, x.columns.isin(level.index[level >= 1]) | x.columns.isin(C.CLOCK_GENES)]
    X = C.Expression.from_log2(x, quantile=0)
    X.level = np.log(level.reindex(X.level.index).fillna(1.0).clip(lower=0.1))
    return X


def covariates(m) -> pd.DataFrame:
    sex = m.sex.astype(str).str.lower().str[0].map({"m": 1.0, "f": 0.0}) if "sex" in m else np.nan
    return pd.DataFrame(dict(age=pd.to_numeric(m.age, errors="coerce"), sex=sex), index=m.index).dropna(axis=1, how="all")


def pattern(X: C.Expression, rows, labels, rng) -> dict:
    """The clock's own pattern in one arm: LR' and the two-arm test (package functions), on adjusted log expression."""
    y = X.y.loc[rows]
    y = y.loc[:, y.std(axis=0) > 0]
    scale = 1.0 if X.counts is None else float(X.counts.median()) / float(np.exp(y.to_numpy().mean()))
    t = pd.DataFrame(np.exp(y.to_numpy(float)) * scale, columns=y.columns)
    if X.counts is None:
        t *= 1e3 / float(np.median(t.to_numpy()))
    clock = C.restrict(C.CLOCK, t.columns)
    t["depth"], t["stratum"] = 1.0, pd.factorize(np.asarray(labels))[0]
    out = dict(n=len(t), LR_p=np.nan, arms="not read")
    if len(t) < 20:
        return out
    try:
        out["LR_p"] = likelihood_test(t, clock, 499, rng)["p"]
        off = arms.sample_offset(t, clock, [g for g in y.columns])
        if off is not None:
            out["arms"] = arms.arms_test(t, clock, off, 199, rng)["arms"]
    except (ValueError, np.linalg.LinAlgError):
        pass
    return out


_P: dict = {}


def score(i):
    c = _P["contrasts"][i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    meta = pd.read_csv(ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str})
    m, case, strata = K.select(meta, c)
    X = expression(c["bundle"], m["sample"]).adjusted(covariates(m))
    labels = np.array([f"{a}|{s}" for a, s in zip(case, strata if strata is not None else [0] * len(case))])
    axes = min(_P["axes"], len(case) // 8)
    clock = C.restrict(C.CLOCK, X.level.index)
    base = dict(name=c["name"], cls=c["cls"], bundle=c["bundle"], design=c["design"], source=c["source"], blind=c["blind"], pool=c["pool"],
                n_case=int(case.sum()), n_control=int((~case).sum()), clock_genes=len(clock.genes))
    rows, comps = [], {}
    pat = {a: pattern(X, m["sample"].astype(str)[k].tolist(), labels[k], np.random.default_rng([SEED, i, j]))
           for j, (a, k) in enumerate((("case", case), ("control", ~case)))}
    own = _P["tissue"].get(c["gtex"])
    for j, (name, w) in enumerate((("shared", _P["shared"]), ("tissue", own))):
        if w is None:
            continue
        w = C.restrict(w, X.level.index)
        row = dict(base, programme=name, genes=len(w.genes), **{f"{a}_{k}": v for a, d in pat.items() for k, v in d.items() if k != "n"})
        if len(w.genes) < MIN_GENES or len(clock.genes) < MIN_CLOCK:
            rows.append(dict(row, readable=False, why="too few genes"))
            continue
        Y = X.without_axes(axes, exclude=w.genes, labels=labels)
        S = C.scores(Y, clock, [w, *C.matched_programmes(X, w, N_SETS, [SEED, i, j])], labels)
        b = C.baseline(S, rng=[SEED, i, j, 1])
        r = C.contrast(S, case, strata, N_PERM, N_BOOT, [SEED, i, j, 2], pairs=m.person.to_numpy() if c["design"] == "pairs" else None)
        ctrl = C.reading(S, ~case)
        ok = b["p_companion"] <= 0.05 and min(r["rel_case"], r["rel_control"]) >= MIN_REL
        why = "" if ok else "outputs do not follow the clock" if b["p_companion"] > 0.05 else "clock read too weakly"
        rows.append(dict(row, readable=ok, why=why, align_pooled=b["align"], companion_q95=b["companion_q95"], p_baseline=b["p_companion"],
                         offset_control_h=ctrl["shift_h"], gain_control=ctrl["gain"],
                         mde_gain=2.8 * float(np.std(r["null_a"].real)), mde_h=2.8 * float(np.std(r["null_a"].imag)) * HOURS,
                         **{k: v for k, v in r.items() if k not in ("dr", "da", "null", "null_a")}))
        comps[f"{c['name']}|{name}"] = r["da"]
    log(c["name"], "done")
    return rows, comps


def programmes():
    t = pd.read_csv(HERE.parents[1] / "output/tissue_programmes.csv")
    return dict(shared=C.shared_programme(), tissue={k: Waveform(tuple(g.gene), g.amp.to_numpy(float), g.hour.to_numpy(float) * C.W24, name=k)
                                                     for k, g in t.groupby("tissue")})


def stage_score(args):
    _P.update(programmes())
    _P["axes"], tag = args.axes, f"_axes{args.axes}" if args.axes else ""
    contrasts, start = SETS[args.set]
    _P["contrasts"] = dict(enumerate(contrasts, start=start))
    with Pool(args.jobs) as pool:      # forked: the workers inherit _P
        res = pool.map(score, list(_P["contrasts"]), chunksize=1)
    pd.DataFrame([r for x in res for r in x[0]]).to_csv(OUT / f"contrasts_{args.set}{tag}.csv", index=False)
    np.savez_compressed(OUT / f"companions_{args.set}{tag}.npz", **{k: v for x in res for k, v in x[1].items()})
    report(OUT / f"contrasts_{args.set}{tag}.csv")


def report(f):
    pd.set_option("display.width", 260, "display.max_columns", 60, "display.max_rows", 200, "display.max_colwidth", 52)
    T = pd.read_csv(f)
    T["gain"] = [f"{a:.2f} ({b:.2f}-{c:.2f})" if a == a else "" for a, b, c in zip(T.gain_ratio, T.gain_lo, T.gain_hi)]
    T["shift"] = [f"{a:+.1f} ({b:+.1f} {c:+.1f})" if a == a else "" for a, b, c in zip(T.shift_h, T.shift_lo, T.shift_hi)]
    for p in ("shared", "tissue"):
        print(f"\n{p} programme")
        print(T[T.programme == p][["name", "n_case", "n_control", "genes", "readable", "align_pooled", "companion_q95", "control_LR_p", "case_LR_p", "control_arms", "case_arms",
                                   "rel_control", "rel_case", "gain", "shift", "p_change", "p_change_companion", "mde_gain", "mde_h"]].round(3).to_string(index=False))


def random_effects(y, se):
    w = 1 / se**2
    m = np.sum(w * y) / w.sum()
    Q = np.sum(w * (y - m) ** 2)
    t2 = max(0.0, (Q - (len(y) - 1)) / (w.sum() - np.sum(w**2) / w.sum()))
    w = 1 / (se**2 + t2)
    return float(np.sum(w * y) / w.sum()), float(w.sum() ** -0.5), float(t2**0.5), float(stats.chi2.sf(Q, len(y) - 1)), w / w.sum()


def stage_pool(args):
    tag = f"_axes{args.axes}" if args.axes else ""
    T = pd.concat([pd.read_csv(OUT / f"contrasts_{k}{tag}.csv") for k in ("first", "second")], ignore_index=True)
    comp = {}
    for f in (OUT / f"companions_{k}{tag}.npz" for k in ("first", "second")):
        comp.update({k: v for k, v in np.load(f).items()})
    rows = []
    for prog in ("shared", "tissue"):
        P = T[(T.programme == prog) & T.readable].copy()
        P["q_change"] = stats.false_discovery_control(P.p_change, method="bh")
        P["broken_link"] = (P.q_change < 0.10) & (P.p_change_companion <= 0.05) & (((P.gain_lo > 1) | (P.gain_hi < 1)) | ((P.shift_lo > 0) | (P.shift_hi < 0)))
        P.to_csv(OUT / f"readable_{prog}{tag}.csv", index=False)
        for label, k in (("all classes", P.pool), ("same source, no lesions", P["pool"] & (P.source == "same") & (P.design == "groups")),
                         ("lesions", P["pool"] & (P.design == "pairs")), ("source differs", P["pool"] & (P.source == "differs")), ("blind", P["pool"] & P.blind)):
            q = P[k]
            if len(q) < 3:
                continue
            m, se, tau, phet, w = random_effects(np.log(q.gain_ratio.to_numpy()), q.log_gain_se.to_numpy())
            sh, sh_se, sh_tau, sh_het, _ = random_effects(q.shift_h.to_numpy(), q.shift_se.to_numpy())
            C_ = np.array([comp[f"{n}|{prog}"] for n in q.name])      # contrasts x (programme + companions), complex change
            pooled = (w[:, None] * C_.real).sum(0)
            F = -2 * np.log(q.p_change).sum()
            rel, rel_se, *_ = random_effects(np.log(q.rel_ratio.to_numpy()), np.maximum((np.log(q.rel_hi) - np.log(q.rel_lo)).to_numpy() / 3.92, 0.02))
            rows.append(dict(programme=prog, set=label, contrasts=len(q), classes=q.cls.nunique(), persons=int((q.n_case + q.n_control).sum()),
                             gain_ratio=np.exp(m), lo=np.exp(m - 1.96 * se), hi=np.exp(m + 1.96 * se), loss_limit_95=1 - np.exp(m - 1.645 * se), p_loss=float(stats.norm.cdf(m / se)),
                             tau=tau, p_het=phet, change=pooled[0], companion_median=np.median(pooled[1:]), companion_q05=np.quantile(pooled[1:], .05),
                             p_companion=float((1 + np.sum(pooled[1:] <= pooled[0])) / len(pooled)), shift_h=sh, shift_lo=sh - 1.96 * sh_se, shift_hi=sh + 1.96 * sh_se, shift_tau=sh_tau,
                             fisher_p=float(stats.chi2.sf(F, 2 * len(q))), clock_rel_ratio=np.exp(rel), clock_rel_lo=np.exp(rel - 1.96 * rel_se), clock_rel_hi=np.exp(rel + 1.96 * rel_se),
                             broken=int(q.broken_link.sum())))
        q = P[P["pool"]]                                                # one estimate per class (post hoc, declared with the second set)
        cl = [dict(cls=k, contrasts=len(g), persons=int((g.n_case + g.n_control).sum()), **dict(zip(("log_gain", "se"), random_effects(np.log(g.gain_ratio.to_numpy()), g.log_gain_se.to_numpy())[:2] if len(g) > 1
                   else (float(np.log(g.gain_ratio.iloc[0])), float(g.log_gain_se.iloc[0]))))) for k, g in q.groupby("cls")]
        cl = pd.DataFrame(cl)
        cl["gain_ratio"], cl["lo"], cl["hi"] = np.exp(cl.log_gain), np.exp(cl.log_gain - 1.96 * cl.se), np.exp(cl.log_gain + 1.96 * cl.se)
        cl.to_csv(OUT / f"classes_{prog}{tag}.csv", index=False)
        m, se, tau, phet, _ = random_effects(cl.log_gain.to_numpy(), cl.se.to_numpy())
        rows.append(dict(programme=prog, set="one estimate per class", contrasts=len(q), classes=len(cl), persons=int((q.n_case + q.n_control).sum()), gain_ratio=np.exp(m), lo=np.exp(m - 1.96 * se),
                         hi=np.exp(m + 1.96 * se), loss_limit_95=1 - np.exp(m - 1.645 * se), p_loss=float(stats.norm.cdf(m / se)), tau=tau, p_het=phet))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / f"pooled{tag}.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 60)
    print(R.round(3).T.to_string())
    for prog in ("shared", "tissue"):
        P = pd.read_csv(OUT / f"readable_{prog}{tag}.csv")
        print(prog, "readable", len(P), "| broken links:", P[P.broken_link].name.tolist(), "| q<0.1:", P[P.q_change < 0.1].name.tolist())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("score", "pool", "report"))
    ap.add_argument("--set", default="first", choices=("first", "second", "alzheimer", "third", "fibrosis"))
    ap.add_argument("--axes", type=int, default=0, help="main expression axes removed (cell mix; post hoc reading)")
    ap.add_argument("--jobs", type=int, default=12)
    a = ap.parse_args()
    limit_threads(4)
    {"score": stage_score, "pool": stage_pool, "report": lambda x: report(OUT / f"contrasts_{x.set}.csv")}[a.stage](a)
