"""A582, second follow-up (POST HOC): gain of lesion outputs read through the person's time (clock of the uninvolved tissue as instrument).

    python pairs_instrument.py --jobs 8     # ../output/{pairs_instrument,pairs_instrument_cohorts}.csv
"""
import argparse
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

N_SETS, N_BOOT, SEED = 200, 2000, 5822
_T: list = []


def cohort(i):
    c, prog, axes = _T[i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    w = A._P["shared"] if prog == "shared" else A._P["tissue"].get(c["gtex"])
    if w is None:
        return None
    m, case, _ = K.select(pd.read_csv(ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)
    X = A.expression(c["bundle"], m["sample"]).adjusted(A.covariates(m))
    clock, w = C.restrict(C.CLOCK, X.level.index), C.restrict(w, X.level.index)
    if len(w.genes) < A.MIN_GENES or len(clock.genes) < A.MIN_CLOCK:
        return None
    lab = case.astype(int)
    Z = X.without_axes(min(axes, len(case) // 8), exclude=w.genes, labels=lab)
    x, q = C._set_terms(Z, clock, lab)
    y = np.array([C._set_terms(Z, v, lab)[0] for v in (w, *C.matched_programmes(X, w, N_SETS, [SEED, i]))]).T
    L, N = np.flatnonzero(case), np.flatnonzero(~case)
    assert (m.person.to_numpy()[L] == m.person.to_numpy()[N]).all()
    n = len(L)
    W = np.vstack([np.ones(n), np.random.default_rng([SEED, i, 1]).multinomial(n, np.ones(n) / n, size=N_BOOT)]) / n
    scale = float(np.mean(np.abs(x) ** 2))                                           # cohorts on one scale: clock variance of the pooled arms
    cov = lambda a, b: W @ (a * np.conj(b)) - (W @ a) * np.conj(W @ b)                # noqa: E731
    D = cov(x[L], x[N])                                                               # shared by lesion and uninvolved clock
    out = dict(name=c["name"], cls=c["cls"], programme=prog, axes=axes, n=n)
    num = {}
    for side, a, b in (("L", L, N), ("N", N, L)):
        full = W[:1] @ (y[a] * np.conj(x[b])[:, None]) - (W[:1] @ y[a]) * np.conj(W[:1] @ x[b])[:, None]        # programme and companions
        boot = cov(y[a][:, 0], x[b])
        own = cov(y[a][:, 0], x[a])
        S = W @ q[a] - np.abs(W @ x[a]) ** 2
        num[side] = dict(iv=full[0].real / scale, iv_b=boot.real / scale, own_b=own.real / scale, S_b=S / scale)
    return out | dict(D_b=D.real / scale, num=num, corr=float(np.abs(D[0]) / np.sqrt(max(num["L"]["S_b"][0] * num["N"]["S_b"][0], 1e-9)) / scale))


def pool(R):
    """Ratios of sums over cohorts, weights = persons."""
    n = np.array([r["n"] for r in R], float)
    s = lambda f: sum(k * f(r) for k, r in zip(n, R)) / n.sum()                       # noqa: E731
    D = s(lambda r: r["D_b"])
    iv = {k: s(lambda r: r["num"][k]["iv_b"]) / D for k in "LN"}                       # replicate 0 = estimate
    own = {k: s(lambda r: r["num"][k]["own_b"]) / s(lambda r: r["num"][k]["S_b"]) for k in "LN"}
    comp = {k: s(lambda r: r["num"][k]["iv"]) / D[0] for k in "LN"}
    q = lambda v: tuple(np.nanquantile(v[1:], [.025, .975]))                          # noqa: E731
    o = dict(cohorts=len(R), persons=int(n.sum()), lesion_uninvolved_corr=float(np.average([r["corr"] for r in R], weights=n)))
    for name, v in (("R_lesion", iv["L"]), ("R_uninvolved", iv["N"]), ("R_ratio", iv["L"] / iv["N"]), ("gain_lesion", own["L"]), ("gain_uninvolved", own["N"]), ("gain_ratio", own["L"] / own["N"]),
                    ("clock_variance_ratio", s(lambda r: r["num"]["L"]["S_b"]) / s(lambda r: r["num"]["N"]["S_b"])), ("R_ratio_over_gain_ratio", iv["L"] / iv["N"] / (own["L"] / own["N"]))):
        o |= {name: v[0], name + "_lo": q(v)[0], name + "_hi": q(v)[1]}
    d = (comp["L"] - comp["N"]) / iv["N"][0]                                           # change on the programme's scale
    return o | dict(change=d[0], companion_q05=float(np.quantile(d[1:], .05)), p_companion=float((1 + (d[1:] <= d[0]).sum()) / len(d)))


def main(a):
    P = A.programmes()
    A._P.update(P)
    pairs = [c for c in K.CONTRASTS + K.SECOND if c["design"] == "pairs"]
    _T.extend((c, p, k) for k in (0, 10) for p in ("shared", "tissue") for c in pairs)
    with Pool(a.jobs) as pl:
        R = [r for r in pl.map(cohort, range(len(_T)), chunksize=1) if r]
    rows, each = [], []
    for k in (0, 10):
        for p in ("shared", "tissue"):
            S = [r for r in R if r["axes"] == k and r["programme"] == p]
            for r in S:
                each.append(dict(name=r["name"], cls=r["cls"], programme=p, axes=k, n=r["n"], corr=r["corr"], **{x: v for x, v in pool([r]).items() if x not in ("cohorts", "persons", "lesion_uninvolved_corr")}))
            for label, sel in (("skin, all", lambda r: r["cls"] == "skin"), ("psoriasis", lambda r: "psoriasis" in r["name"]), ("atopic dermatitis", lambda r: "atopic" in r["name"]), ("other lesions", lambda r: r["cls"] != "skin")):
                g = [r for r in S if sel(r)]
                if g:
                    rows.append(dict(set=label, programme=p, axes=k, **pool(g)))
    pd.DataFrame(rows).to_csv(A.OUT / "pairs_instrument.csv", index=False)
    pd.DataFrame(each).to_csv(A.OUT / "pairs_instrument_cohorts.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 60, "display.max_rows", 100)
    print(pd.DataFrame(rows).round(2).T.to_string())
    print(pd.DataFrame(each)[["name", "programme", "axes", "n", "corr", "R_lesion", "R_uninvolved", "R_ratio", "R_ratio_lo", "R_ratio_hi", "gain_ratio", "clock_variance_ratio"]].round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    limit_threads(4)
    main(a)
