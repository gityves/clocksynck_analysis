"""A582, third follow-up, second part (POST HOC): the tissue's own outputs lose part of their link in disease (`ungated.py`). Is it lost
identity? The genes of a tissue's programme are split by their mean level in the disease: lower, stable (change below a quarter), higher.
Cells that came with the disease and carry a gene without its rhythm would thin out the `higher` genes; a loss of the link hits all three.
Also by source of the controls (collected like the cases, or from donors).

    python identity.py [--jobs 10]      # ../output/identity.csv
"""
import argparse
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

import a582 as A
import contrasts as K
import ungated as U
from bundle import ROOT
from clocksync.config import limit_threads
from common import clock_outputs as C

STEP = np.log(1.25)
_T: list = []


def terms(i):
    s, c, axes = _T[i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    w = A._P["tissue"].get(c["gtex"])
    if w is None or not c["pool"]:
        return []
    m, case, strata = K.select(pd.read_csv(ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)
    X = A.expression(c["bundle"], m["sample"]).adjusted(A.covariates(m))
    clock, w = C.restrict(C.CLOCK, X.level.index), C.restrict(w, X.level.index)
    if len(w.genes) < A.MIN_GENES or len(clock.genes) < A.MIN_CLOCK:
        return []
    st = np.zeros(len(case), int) if strata is None else pd.factorize(strata)[0]
    labels = np.array([f"{a}|{b}" for a, b in zip(case, st)])
    y = X.y[list(w.genes)]
    d = y[case].mean() - y[~case].mean()
    Y = X.without_axes(min(axes, len(case) // 8), exclude=w.genes, labels=labels)
    unit, rng, out = pd.factorize(m.person)[0], np.random.default_rng([U.SEED, i, 7]), []
    if c["design"] == "pairs":
        W = rng.multinomial(unit.max() + 1, np.ones(unit.max() + 1) / (unit.max() + 1), size=U.N)[:, unit].astype(float)
    else:
        W = np.zeros((U.N, len(case)))
        for g in np.unique(labels):
            j = np.flatnonzero(labels == g)
            W[:, j] = rng.multinomial(len(j), np.ones(len(j)) / len(j), size=U.N)
    for name, k in (("all", d.abs() < np.inf), ("lower", d < -STEP), ("stable", d.abs() <= STEP), ("higher", d > STEP)):
        v = C.restrict(w, set(d.index[k]))
        if len(v.genes) < 12:
            continue
        S = C.scores(Y, clock, [v], labels)
        mean = lambda V: ((V / V.sum(1, keepdims=True)) @ S.p[:, 0], (V / V.sum(1, keepdims=True)) @ S.q)      # noqa: E731
        obs, boot = [mean(np.array(a, float)[None]) for a in (case, ~case)], [mean(a * W) for a in (case, ~case)]
        x2 = [float(np.mean(np.abs(S.x[a]) ** 2)) for a in (case, ~case)]
        out.append(dict(name=c["name"], cls=c["cls"], genes=len(v.genes), group=name, axes=axes, source=c["source"], design=c["design"], n_case=int(case.sum()), n_control=int((~case).sum()),
                        rel=[float(o[1][0] / q) for o, q in zip(obs, x2)], p=np.array([o[0][0] for o in obs]), s=np.array([o[1][0] for o in obs]), pb=np.array([b[0] for b in boot]), sb=np.array([b[1] for b in boot])))
    return out


def pooled(R):
    w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / r["s"].mean() for r in R])
    g = sum(k * r["p"].real for k, r in zip(w, R)) / sum(k * r["s"] for k, r in zip(w, R))
    b = sum(k * r["pb"].real for k, r in zip(w, R)) / sum(k * r["sb"] for k, r in zip(w, R))
    lo, hi = np.quantile(b[0] / b[1], [.025, .975])
    return dict(cohorts=len(R), persons=sum(r["n_case"] + r["n_control"] for r in R), genes=float(np.mean([r["genes"] for r in R])), gain_control=g[1], gain_case=g[0], ratio=g[0] / g[1], lo=lo, hi=hi)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--jobs", type=int, default=10)
    a = a.parse_args()
    A._P.update(A.programmes())
    _T.extend((s, c, axes) for axes in (0, 10) for s, L, _ in U.SETS for c in L)
    with Pool(a.jobs) as pl:
        R = [r for v in pl.map(terms, range(len(_T)), chunksize=1) for r in v if min(r["rel"]) >= A.MIN_REL]
    rows = []
    for axes in (0, 10):
        for label, f in (("all", lambda r: True), ("controls collected like cases", lambda r: r["source"] == "same"), ("  of these, separate persons", lambda r: r["source"] == "same" and r["design"] == "groups"),
                         ("  of these, lesion against own tissue", lambda r: r["design"] == "pairs"), ("controls from donors", lambda r: r["source"] == "differs"), ("  donors, without lung fibrosis", lambda r: r["source"] == "differs" and r["cls"] != "lung fibrosis"),
                         ("lung fibrosis", lambda r: r["cls"] == "lung fibrosis")):
            for g in ("all", "lower", "stable", "higher"):
                q = [r for r in R if r["axes"] == axes and r["group"] == g and f(r)]
                if len(q) > 1:
                    rows.append(dict(reading="cell mix removed" if axes else "as measured", cohort_set=label, genes_by_level=g, **pooled(q)))
    T = pd.DataFrame(rows)
    T.to_csv(A.OUT / "identity.csv", index=False)
    pd.set_option("display.width", 220, "display.max_rows", 200)
    print(T.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
