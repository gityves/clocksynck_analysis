"""A622, step 5: how much does the level of the clock genes change in each disease cohort of A619?

    python levels.py terms --jobs 6     # ../output/levels.pkl; prints sizes of the cohorts only, nothing about cases against controls

Per gene: difference of the means, case - control, with strata, age and sex in the model (lesions: within persons), over the standard deviation within the
arms. D^2 = mean over the genes of (difference^2 - its sampling variance): 0 if nothing has changed. The same for 1,000 expression-matched gene sets, and for
the clock genes with labels exchanged within strata or persons."""
from __future__ import annotations

import argparse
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

M, C = Q.M, Q.C
A, K = M.A, M.K
OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_PERM = 622, 1000, 2000
_T: list = []


def differences(Y, case, strata, unit, D=None):
    """(standardised difference, its sampling variance, raw difference) per column of Y (samples x genes)."""
    case = np.asarray(case, float)
    if unit is not None:                                                  # samples sorted by person, control first
        n = unit.max() + 1
        a, b = (np.zeros((n, Y.shape[1])) for _ in range(2))
        a[unit[case == 1]], b[unit[case == 0]] = Y[case == 1], Y[case == 0]
        sd = np.sqrt((a.var(0, ddof=1) + b.var(0, ddof=1)) / 2)
        raw, v = (a - b).mean(0), (a - b).var(0, ddof=1) / n
        return raw / sd, v / sd**2, raw
    F = np.c_[pd.get_dummies(pd.Series(strata)).to_numpy(float), *([] if D is None else [D])]
    B = np.linalg.qr(F)[0]
    c = case - B @ (B.T @ case)
    y = Y - B @ (B.T @ Y)
    raw = c @ y / (c @ c)
    s2 = ((y - np.outer(c, raw)) ** 2).sum(0) / (len(Y) - B.shape[1] - 1)
    return raw / np.sqrt(s2), np.full(Y.shape[1], 1 / (c @ c)), raw


def cohort(i):
    c = _T[i]
    Q.limit_threads(1)
    warnings.filterwarnings("ignore")
    m, case, strata = K.select(pd.read_csv(M.ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)
    st = np.zeros(len(case), int) if strata is None else pd.factorize(strata)[0]
    unit = pd.factorize(m.person)[0] if c["design"] == "pairs" else None
    X = A.expression(c["bundle"], m["sample"])
    D = A.covariates(m)
    D = D.fillna(D.mean())
    D = D.loc[:, D.std() > 0].to_numpy(float)
    D = (D - D.mean(0)) / D.std(0) if D.shape[1] and unit is None else None
    clock = C.restrict(C.CLOCK, X.level.index)
    if len(clock.genes) < A.MIN_CLOCK:
        return None
    Y = X.y.to_numpy(float)
    Y = Y - Y.mean(1, keepdims=True)
    d, v, raw = differences(Y, case, st, unit, D)
    at = X.y.columns.get_indexer(list(clock.genes))
    sets = np.array([X.y.columns.get_indexer(list(s.genes)) for s in C.matched_programmes(X, clock, N_SETS, [SEED, i, 1])])
    excess = d**2 - v
    P = M.resample(case, st, unit, np.random.default_rng([SEED, i, 2]), N_PERM)[1]
    null = np.array([differences(Y[:, at], p, st, unit, D)[0] for p in P])
    M.log(c["name"], "read")
    return dict(name=c["name"], cls=c["cls"], bundle=c["bundle"], design=c["design"], n_case=int(case.sum()), n_control=int((~case).sum()), genes=list(clock.genes), d=d[at], v=v[at], raw=raw[at],
                D2=float(excess[at].mean()), sets=excess[sets].mean(1), null=null.astype(np.float32), changed=float(np.mean(np.abs(d[at]) > 1.96 * np.sqrt(v[at]))), changed_sets=np.mean(np.abs(d[sets]) > 1.96 * np.sqrt(v[sets]), 1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("terms",))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    main = {r["name"] for r in Q.main_pool(pickle.load(open(Q.OUT / "terms.pkl", "rb")))}
    _T[:] = [c for c in M.contrasts() if c["name"] in main]
    with Pool(a.jobs) as p:
        R = [r for r in p.map(cohort, range(len(_T)), chunksize=1) if r]
    pickle.dump(R, open(OUT / "levels.pkl", "wb"))
    M.log(len(R), "cohorts read of", len(main), "| clock genes per cohort", min(len(r["genes"]) for r in R), "to", max(len(r["genes"]) for r in R))
