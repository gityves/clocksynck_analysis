"""A586 (registered in paper/docs/registered_experiments.md): tumour outputs against the tumour's own clock and the patient's.

    python a586.py --jobs 8 --axes 10 | 0      # ../output/{contrasts_cancer,contrasts_cancer2,two_clocks,pooled,tests}[_axes10].csv
"""
import argparse
import sys
import warnings
from argparse import Namespace
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[2] / "A585_treatment_link/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a582 as A  # noqa: E402
import a585 as TX  # noqa: E402
import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

A.OUT = HERE.parents[1] / "output"
N_SETS, N_BOOT, SEED = 200, 1000, 586


def solve(W, x, q, y):
    """y = alpha x_own + beta x_other for every row of patient weights W and every programme. x, q: patients x 2 (own, other); the
    variances on the diagonal are the shared ones (reading noise removed). Returns alpha, beta: rows x programmes."""
    W = W / W.sum(1, keepdims=True)
    mx, my = W @ x, W @ y
    S = W @ q - np.abs(mx) ** 2                                                     # rows x 2
    M = W @ (x[:, 0] * np.conj(x[:, 1])) - mx[:, 0] * np.conj(mx[:, 1])               # E[own other*]
    a = (W * np.conj(x[:, 0])[None]) @ y - my * np.conj(mx[:, :1])                    # E[y own*]
    b = (W * np.conj(x[:, 1])[None]) @ y - my * np.conj(mx[:, 1:])
    det = (S[:, 0] * S[:, 1] - np.abs(M) ** 2)[:, None]
    # E[y own*] = alpha S_own + beta M*;  E[y other*] = alpha M + beta S_other
    alpha = (a * S[:, 1:] - b * np.conj(M)[:, None]) / det
    beta = (b * S[:, :1] - a * M[:, None]) / det
    return alpha, beta, a / S[:, :1], S, M


def two_clocks(task):
    i, c, prog = task
    limit_threads(1)
    warnings.filterwarnings("ignore")
    w = A._P["shared"] if prog == "shared" else A._P["tissue"].get(c["gtex"])
    if w is None:
        return None
    m, case, _ = K.select(pd.read_csv(ROOT / c["bundle"] / "meta.csv", dtype={"sample": str, "person": str}), c)
    X = A.expression(c["bundle"], m["sample"]).adjusted(A.covariates(m))
    clock, w = C.restrict(C.CLOCK, X.level.index), C.restrict(w, X.level.index)
    if len(w.genes) < A.MIN_GENES or len(clock.genes) < A.MIN_CLOCK:
        return None
    Z = X.without_axes(min(A._P["axes"], len(case) // 8), exclude=w.genes, labels=case)
    x, q = C._set_terms(Z, clock, case.astype(int))
    y = np.array([C._set_terms(Z, v, case.astype(int))[0] for v in (w, *C.matched_programmes(X, w, N_SETS, [SEED, i]))]).T
    n = len(case) // 2                                                              # rows sorted by patient: normal, tumour
    T, N = np.flatnonzero(case), np.flatnonzero(~case)
    assert (m.person.to_numpy()[T] == m.person.to_numpy()[N]).all()
    W = np.vstack([np.ones(n), np.random.default_rng([SEED, i, 1]).multinomial(n, np.ones(n) / n, size=N_BOOT)]).astype(float)
    out = []
    for side, own, other in (("tumour", T, N), ("normal", N, T)):
        xx, qq = np.c_[x[own], x[other]], np.c_[q[own], q[other]]
        al, be, g, S, M = solve(W[:1], xx, qq, y[own])
        ab, bb, gb, *_ = solve(W[1:], xx, qq, y[own][:, :1])
        out.append(dict(name=c["name"], source=c["name"].split("(")[1][:-1], programme=prog, side=side, patients=n, alpha=al[0], beta=be[0], gain=g[0], alpha_b=ab[:, 0], beta_b=bb[:, 0], gain_b=gb[:, 0],
                        rel_own=float(S[0, 0] / np.mean(np.abs(xx[:, 0]) ** 2)), rel_other=float(S[0, 1] / np.mean(np.abs(xx[:, 1]) ** 2)),
                        clock_corr=float(np.abs(M[0]) / np.sqrt(max(S[0, 0] * S[0, 1], 1e-12)))))
    return out


def spread(b):
    return ((np.quantile(b.real, .84) - np.quantile(b.real, .16)) / 2) ** 2


def pool_two(R):
    """Per source, programme and side: alpha and beta over cancers in units of the pooled normal gain (cancers with both clocks read)."""
    rows = []
    for (src, prog), g in pd.DataFrame(R).groupby(["source", "programme"]):
        ok = set(g[(g.rel_own >= A.MIN_REL) & (g.rel_other >= A.MIN_REL)].name)
        nrm = g[(g.side == "normal") & g.name.isin(ok)]
        wn = np.array([1 / spread(b) for b in nrm.gain_b])
        wn /= wn.sum()
        unit = float(sum(w * v[0].real for w, v in zip(wn, nrm.gain)))
        ub = sum(w * v.real for w, v in zip(wn, nrm.gain_b))
        for side in ("tumour", "normal"):
            s = g[(g.side == side) & g.name.isin(ok)]
            row = dict(source=src, programme=prog, side=side, cancers=len(s), patients=int(s.patients.sum()), clock_corr=float(np.average(s.clock_corr, weights=s.patients)))
            for k in ("alpha", "beta", "gain"):
                w = np.array([1 / spread(b) for b in s[k + "_b"]])
                w /= w.sum()
                v = sum(a * z.real for a, z in zip(w, s[k])) / unit                                     # programme and companions
                b = sum(a * z.real for a, z in zip(w, s[k + "_b"])) / ub
                lo, hi = np.quantile(b, [.025, .975])
                row |= {k: v[0], f"{k}_lo": lo, f"{k}_hi": hi, f"{k}_companion_q95": float(np.quantile(v[1:], .95)), f"{k}_p_companion": float((1 + (v[1:] >= v[0]).sum()) / len(v))}
            rows.append(row)
    return pd.DataFrame(rows)


def main(a):
    A.OUT.mkdir(parents=True, exist_ok=True)
    tag = f"_axes{a.axes}" if a.axes else ""
    if not a.pool_only:
        for s in ("cancer", "cancer2"):
            A.stage_score(Namespace(set=s, axes=a.axes, jobs=a.jobs))
    A._P.update(A.programmes())
    A._P["axes"] = a.axes
    tasks = [(st + i, c, p) for cs, st in ((K.CANCER, 800), (K.CANCER2, 900)) for i, c in enumerate(cs) for p in ("shared", "tissue")]
    A._P["tasks"] = tasks
    with Pool(a.jobs) as pool:
        R = [r for x in pool.map(run, range(len(tasks)), chunksize=1) if x for r in x]
    pd.DataFrame([{k: (abs(v[0]) if k in ("alpha", "beta", "gain") else v) for k, v in r.items() if not k.endswith("_b")} for r in R]).to_csv(A.OUT / f"two_clocks_cancers{tag}.csv", index=False)
    two = pool_two(R)
    two.to_csv(A.OUT / f"two_clocks{tag}.csv", index=False)
    rows, tests = [], []
    for s, src in (("cancer", "TCGA"), ("cancer2", "CPTAC")):
        T, comp = pd.read_csv(A.OUT / f"contrasts_{s}{tag}.csv"), dict(np.load(A.OUT / f"companions_{s}{tag}.npz").items())
        for prog in ("shared", "tissue"):
            q = T[(T.programme == prog) & T.readable]
            if len(q):
                g = TX.pooled(q, comp, prog)
                rows.append(dict(source=src, programme=prog, of=int((T.programme == prog).sum()), **g))
                tests.append(dict(source=src, programme=prog, test="H586.1", value=g["gain_ratio"], lo=g["lo"], hi=g["hi"], p=g["p_gain_down"], p_companion=g["p_companion_down"],
                                  passed=g["p_gain_down"] < 0.05 and g["p_companion_down"] <= 0.05, note=f"loss limit {1 - g['lower_95']:.2f}"))
    for r in two[two.side == "tumour"].itertuples():
        for h, k in (("H586.2", "alpha"), ("H586.3", "beta")):
            lo = getattr(r, k + "_lo")
            tests.append(dict(source=r.source, programme=r.programme, test=h, value=getattr(r, k), lo=lo, hi=getattr(r, k + "_hi"), p_companion=getattr(r, k + "_p_companion"),
                              passed=lo > 0 and getattr(r, k + "_p_companion") <= 0.05))
    P, H = pd.DataFrame(rows), pd.DataFrame(tests)
    P.to_csv(A.OUT / f"pooled{tag}.csv", index=False)
    H.to_csv(A.OUT / f"tests{tag}.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 60)
    print(P.drop(columns=["log_m", "log_se"]).round(3).T.to_string(), "\n\n", two.round(2).to_string(index=False), "\n\n", H.round(3).to_string(index=False))


def run(i):
    return two_clocks(A._P["tasks"][i])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--axes", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--pool-only", action="store_true")
    a = ap.parse_args()
    limit_threads(4)
    main(a)
