"""A526: do patients whose cancer cells carry more tumour-private expression variation lose more of the patient's
shared clock state relative to their fibroblasts?

Registered in paper/docs/registered_experiments.md (A526). Units as A524 (purified cancer cells and the fibroblasts of
the same patients, read on the A513 anchors without fibroblasts). Exposure: the private magnitude A of each patient's
cancer-cell pseudobulk (genome-wide, clock-like and responsive genes removed, deviation from the stratum mean, net of
counting variance). `clocksync.moments.paired_contrast(exposure=A)` gives the high- minus low-exposure trend of the
cancer-minus-fibroblast contrast on every axis; null: A permuted within stratum (2,000 draws). Pooled over cancers by
inverse variance.

    python a526.py --stage power [--jobs 6]   null SDs and MDE (no estimate, no exposure distribution) -> power.csv
    python a526.py --stage score [--jobs 6]   trends, families, sensitivities, cross-cancer             -> *.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import norm, spearmanr

from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES
from clocksync.config import limit_threads
from clocksync.moments import paired_contrast

import a513
import a524
from a524 import CASE, log, pooled

OUT = a513.OUT / "a526"
REF = a524.REFS["fibroblast"]
SEED, N_PERM = 526, 2000
MDE_K, MDE_MAX = 2.49, 0.30
META = ["donor", "compartment", "stratum", "n_cells", "depth"]
MIN_STRATUM = 3


def private_magnitude(t: pd.DataFrame, comp: str, genes: list[str] | None = None):
    """Per patient: mean over genes of (squared deviation from the stratum mean of log1p CP10k minus counting variance).
    Genes (if not given): genome-wide columns minus clock-like and responsive genes, mean CP10k >= 1 over `comp` rows."""
    x = t[t.compartment == comp].drop_duplicates("donor").set_index("donor")
    cols = [c for c in t.columns if c not in META]
    L = x[cols].sum(1).to_numpy(float)
    if genes is None:
        drop = {g.upper() for g in set(CLOCK_LIKE) | set(RESPONSIVE_GENES)}
        cp_all = x[cols].to_numpy(float) / L[:, None] * 1e4
        keep = (cp_all.mean(0) >= 1.0) & np.array([c.upper() not in drop for c in cols])
        genes = [c for c, k in zip(cols, keep) if k]
    cp = x[genes].to_numpy(float) / L[:, None] * 1e4
    y = np.log1p(cp)
    A = pd.Series(np.nan, index=x.index)
    for s, idx in x.groupby("stratum").indices.items():
        if len(idx) < MIN_STRATUM:
            continue
        d = y[idx] - y[idx].mean(0)
        m = cp[idx].mean(0)
        v = (1e4 / L[idx])[:, None] * m / (1 + m) ** 2
        A.iloc[idx] = (d ** 2 - v).mean(1)
    return A, genes, x


def exposures(t: pd.DataFrame) -> pd.DataFrame:
    a, genes, x = private_magnitude(t, CASE)
    f, _, _ = private_magnitude(t, REF, genes)
    e = pd.DataFrame({"A": a, "A_fib": f.reindex(a.index)})
    e["rel"] = e.A - e.A_fib
    # s1: A residualised on log library size and log n_cells (OLS within cancer)
    lib = np.log(x[[c for c in t.columns if c not in META]].sum(1))
    nc = np.log(x.n_cells.astype(float))
    ok = e.A.notna()
    X = np.c_[np.ones(ok.sum()), lib[ok], nc[ok]]
    b = np.linalg.lstsq(X, e.A[ok].to_numpy(), rcond=None)[0]
    e["A_resid"] = np.nan
    e.loc[ok, "A_resid"] = e.A[ok].to_numpy() - X @ b
    e["n_genes"] = len(genes)
    return e


def trend(t, host, exp: pd.Series, ws: dict, jobs: int) -> pd.DataFrame:
    names = list(ws)
    chunks = [names[i::jobs] for i in range(jobs)] if jobs > 1 and len(names) > 1 else [names]
    keep = META + sorted(set().union(*(ws[n].genes for n in names)))
    tt = t[[c for c in keep if c in t.columns]]
    ex = exp.dropna()
    parts = Parallel(n_jobs=min(jobs, len(chunks)))(delayed(paired_contrast)(
        tt, {n: ws[n] for n in ch}, {CASE: REF}, {CASE: host}, n_perm=N_PERM, seed=SEED, style="fit4", exposure=ex)
        for ch in chunks if ch)
    m = pd.concat(parts, ignore_index=True)
    m["family"] = m.source.str.replace(r"_\d+$", "", regex=True)
    return m


def power(jobs):
    rows = []
    for c, (t, host, anc) in a524.units(REF).items():
        e = exposures(t)
        m = trend(t, host, e.A, a524.waveforms(t, False), 1)
        for ax in ("coupling", "noise"):
            r = m[m.axis == ax].iloc[0]
            rows.append(dict(cancer=c, axis=ax, n=int(r.n), n_exposed=int(e.A.notna().sum()), null_sd=float(r.sd)))
    p = pd.DataFrame(rows)
    pool = []
    for ax, g in p.groupby("axis"):
        sd = float(1 / np.sqrt((1 / g.null_sd ** 2).sum()))
        pool.append(dict(cancer="pooled", axis=ax, n=int(g.n.sum()), null_sd=sd, mde=MDE_K * sd,
                         decidable=MDE_K * sd <= MDE_MAX))
    p["mde"] = MDE_K * p.null_sd
    p = pd.concat([p, pd.DataFrame(pool)], ignore_index=True)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.to_string(index=False))


def score(jobs):
    pw = pd.read_csv(OUT / "power.csv")
    if not bool(pw[(pw.cancer == "pooled") & (pw.axis == "coupling")].decidable.iloc[0]):
        raise SystemExit("not decidable: power note only")
    a524m = pd.read_csv(a513.OUT / "a524/per_cancer.csv").set_index("cancer")
    allm, expo = [], []
    for c, (t, host, anc) in a524.units(REF).items():
        e = exposures(t)
        expo.append(e.assign(cancer=c))
        log(f"{c}: primary + families")
        m = trend(t, host, e.A, a524.waveforms(t, True), jobs).assign(exposure="A")
        clock = {"clock": a524.waveforms(t, False)["clock"]}
        sens = [trend(t, host, e[k], clock, 1).assign(exposure=k) for k in ("A_resid", "rel")]
        allm.append(pd.concat([m] + sens, ignore_index=True).assign(cancer=c))
    M = pd.concat(allm, ignore_index=True)
    M.to_csv(OUT / "trends.csv", index=False)
    E = pd.concat(expo)
    E.groupby("cancer")[["A", "A_fib", "rel", "n_genes"]].median().to_csv(OUT / "exposure_by_cancer.csv")

    rows, per = [], []
    for ax in ("coupling", "noise", "shared", "variance"):
        for ex in ("A", "A_resid", "rel"):
            cl = M[(M.family == "clock") & (M.axis == ax) & (M.exposure == ex)].set_index("cancer")
            est, Z, se = pooled(cl.estimate, cl.sd)
            r = dict(axis=ax, exposure=ex, cancers=len(cl), patients=int(cl.n.sum()), E=est, se=se, Z=Z)
            if ex == "A" and ax in ("coupling", "noise"):
                for f in ("off", "responsive"):
                    fz = np.array([pooled(g.set_index("cancer").estimate, g.set_index("cancer").sd)[1]
                                   for _, g in M[(M.family == f) & (M.axis == ax) & (M.exposure == "A")].groupby("source")])
                    r[f"pct_{f}"] = float((fz <= Z).mean())
                    r[f"q05_Z_{f}"], r[f"q95_Z_{f}"] = float(np.quantile(fz, .05)), float(np.quantile(fz, .95))
            rows.append(r)
            if ex == "A":
                per.append(cl[["n", "estimate", "sd", "z"]].assign(axis=ax))
    T = pd.DataFrame(rows)
    pc = T[(T.axis == "coupling") & (T.exposure == "A")].iloc[0]
    pn = T[(T.axis == "noise") & (T.exposure == "A")].iloc[0]
    p1, p2 = norm.cdf(pc.Z), norm.sf(pn.Z)
    holm = np.minimum(1, np.maximum.accumulate(np.sort([p1, p2]) * np.array([2, 1])))
    h = dict(zip(np.argsort([p1, p2]), holm))
    v = dict(Z_coupling=pc.Z, p1=p1, holm1=h[0], H526_1=h[0] < 0.05,
             Z_noise=pn.Z, p2=p2, holm2=h[1], H526_2=h[1] < 0.05,
             clock_specific=bool(pc.Z < pc.q05_Z_off and pc.Z < pc.q05_Z_responsive))
    T.to_csv(OUT / "pooled.csv", index=False)
    pd.DataFrame([v]).to_csv(OUT / "tests.csv", index=False)
    pd.concat(per).reset_index().to_csv(OUT / "per_cancer.csv", index=False)

    xb = pd.read_csv(OUT / "exposure_by_cancer.csv").set_index("cancer").join(a524m[["estimate"]])
    cc = [dict(measure=k, rho=float(spearmanr(xb[k], xb.estimate)[0]), p=float(spearmanr(xb[k], xb.estimate)[1]),
               n=len(xb)) for k in ("A", "rel")]
    pd.DataFrame(cc).to_csv(OUT / "cross_cancer.csv", index=False)
    print(T.round(4).to_string(index=False))
    print(pd.DataFrame([v]).T.to_string())
    print(pd.DataFrame(cc).round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads()
    OUT.mkdir(parents=True, exist_ok=True)
    power(a.jobs) if a.stage == "power" else score(a.jobs)
