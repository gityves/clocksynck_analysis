"""A582, third follow-up (POST HOC, 2026-12-24, after A596): the link between clock and outputs pooled over cohorts without asking each
cohort to show it first.

Why: a cohort counted as readable only if its outputs followed the clock over both arms together. Cases usually outnumber controls, so a
disease that cuts the link altogether would make its cohorts unreadable and drop out. Here the numerators E[y x*] and the clock's shared
variances are summed over cohorts before dividing, each arm on its own; only the clock has to be read (reliability >= 0.3 in both arms).

    gain(arm) = sum_c w_c Re E_arm[y x*] / sum_c w_c S_x,arm      w: harmonic group size over the cohort's clock variance

    python ungated.py score [--cohorts disease|cancer|treatment|new] [--jobs 10]     # ../output/ungated_terms{,_axes10}[_<cohorts>].pkl
    python ungated.py pool  [--cohorts ...]                                 # ../output/{ungated,ungated_classes}[_<cohorts>].csv
"""
import argparse
import pickle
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
from clocksync.waveform import HOURS  # noqa: E402
from common import clock_outputs as C  # noqa: E402

SETS = [(k, *A.SETS[k]) for k in ("first", "second", "third", "fibrosis")]                  # disease
GROUPS = {"disease": SETS, "cancer": [(k, *A.SETS[k]) for k in ("cancer", "cancer2")], "treatment": [("treatment", *A.SETS["treatment"])]}
N_SETS, N, SEED = 200, 1000, 5823
_T: list = []


def terms(i):
    """Means of y x* and of the clock's shared variance per arm: observed, resampled persons, exchanged labels."""
    s, c, prog, axes = _T[i]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    w = A._P["shared"] if prog == "shared" else A._P["tissue"].get(c["gtex"])
    if w is None:
        return None
    m, case, strata = K.select(pd.read_csv(ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)
    X = A.expression(c["bundle"], m["sample"]).adjusted(A.covariates(m))
    clock, w = C.restrict(C.CLOCK, X.level.index), C.restrict(w, X.level.index)
    if len(w.genes) < A.MIN_GENES or len(clock.genes) < A.MIN_CLOCK:
        return None
    st = np.zeros(len(case), int) if strata is None else pd.factorize(strata)[0]
    labels = np.array([f"{a}|{b}" for a, b in zip(case, st)])
    Y = X.without_axes(min(axes, len(case) // 8), exclude=w.genes, labels=labels)
    S = C.scores(Y, clock, [w, *C.matched_programmes(X, w, N_SETS, [SEED, i])], labels)
    rng = np.random.default_rng([SEED, i, 1])
    unit = pd.factorize(m.person)[0]
    arms = np.array([case, ~case], float)
    if c["design"] == "pairs":
        n = unit.max() + 1
        W = rng.multinomial(n, np.ones(n) / n, size=N)[:, unit].astype(float)
        P = case ^ (rng.random((N, n)) < .5)[:, unit]
    else:
        W, P = np.zeros((N, len(case))), np.tile(case, (N, 1))
        for v in np.unique(st):
            k = np.flatnonzero(st == v)
            P[:, k] = rng.permuted(P[:, k], axis=1)
            for a in (True, False):
                j = k[case[k] == a]
                W[:, j] = rng.multinomial(len(j), np.ones(len(j)) / len(j), size=N)
    def mean(V, cols=slice(None)):
        V = V / V.sum(1, keepdims=True)
        return V @ S.p[:, cols], V @ S.q
    obs = [mean(a[None]) for a in arms]
    boot, null = [mean(a * W, [0]) for a in arms], [mean(1.0 * v, [0]) for v in (P, ~P)]
    x2 = [float((a * np.abs(S.x) ** 2).sum() / a.sum()) for a in arms]
    return dict(set=s, name=c["name"], cls=c["cls"], programme=prog, axes=axes, design=c["design"], source=c["source"], pool=c["pool"], kind=c.get("kind", ""), n_case=int(case.sum()), n_control=int((~case).sum()),
                rel=[float(o[1][0] / v) for o, v in zip(obs, x2)], p=np.array([o[0][0] for o in obs]), s=np.array([o[1][0] for o in obs]),
                p_boot=np.array([b[0][:, 0] for b in boot]), s_boot=np.array([b[1] for b in boot]), p_null=np.array([b[0][:, 0] for b in null]), s_null=np.array([b[1] for b in null]))


def pooled(R):
    """Gains of both arms over the cohorts R (arm 0: cases), their ratio and difference."""
    w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / max(r["s"].mean(), 1e-9) for r in R])
    num, den = sum(k * r["p"].real for k, r in zip(w, R)), sum(k * r["s"] for k, r in zip(w, R))
    g = num / den[:, None]                                                            # arms x (programme, companions)
    b = sum(k * r["p_boot"].real for k, r in zip(w, R)) / sum(k * r["s_boot"] for k, r in zip(w, R))
    z = sum(k * r["p_null"].real for k, r in zip(w, R)) / sum(k * r["s_null"] for k, r in zip(w, R))
    q = lambda v: tuple(np.nanquantile(v, [.025, .975]))                              # noqa: E731
    d, dn = g[0, 0] - g[1, 0], z[0] - z[1]
    turn = sum(k * r["p"][:, 0] for k, r in zip(w, R))
    comp = g[:, 1:]
    return dict(cohorts=len(R), n_case=sum(r["n_case"] for r in R), n_control=sum(r["n_control"] for r in R), gain_control=g[1, 0], control_lo=q(b[1])[0], control_hi=q(b[1])[1],
                control_companion_q95=float(np.quantile(comp[1], .95)), gain_case=g[0, 0], case_lo=q(b[0])[0], case_hi=q(b[0])[1], case_companion_q95=float(np.quantile(comp[0], .95)), ratio=g[0, 0] / g[1, 0],
                ratio_lo=q(b[0] / b[1])[0], ratio_hi=q(b[0] / b[1])[1], difference=d, diff_lo=q(b[0] - b[1])[0], diff_hi=q(b[0] - b[1])[1], p=float((1 + (np.abs(dn) >= abs(d)).sum()) / (1 + len(dn))),
                p_companion=float((1 + (comp[0] - comp[1] <= d).sum()) / (1 + comp.shape[1])), shift_h=float(np.angle(turn[0] / turn[1]) * HOURS))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("score", "pool"))
    ap.add_argument("--cohorts", default="disease", choices=("disease", "cancer", "treatment", "new"))
    ap.add_argument("--jobs", type=int, default=10)
    a = ap.parse_args()
    if a.cohorts == "new":                                                            # A597: one contrast per bundle c97_*
        GROUPS["new"] = [("new", K.new_cohorts(ROOT, shared=HERE.parents[2] / "A597_own_outputs/output/shared_samples.csv"), 1300)]
    tag = "" if a.cohorts == "disease" else f"_{a.cohorts}"
    if a.stage == "score":
        A._P.update(A.programmes())
        for axes in (0, 10):
            _T[:] = [(s, c, p, axes) for s, L, _ in GROUPS[a.cohorts] for c in L for p in ("shared", "tissue")]
            with Pool(a.jobs) as pl:
                R = [r for r in pl.map(terms, range(len(_T)), chunksize=1) if r]
            pickle.dump(R, open(A.OUT / f"ungated_terms{'_axes10' if axes else ''}{tag}.pkl", "wb"))
            A.log("axes", axes, len(R), "readings")
    rows, cls = [], []
    for axes in (0, 10):
        T = pickle.load(open(A.OUT / f"ungated_terms{'_axes10' if axes else ''}{tag}.pkl", "rb"))
        for prog in ("shared", "tissue"):
            ok = [r for r in T if r["programme"] == prog and r["pool"] and min(r["rel"]) >= A.MIN_REL]
            skin, fib = lambda r: r["cls"] == "skin", lambda r: r["cls"] == "lung fibrosis"                  # noqa: E731
            for r in ok:
                r.setdefault("kind", "")
            for label, f in (("all cohorts", lambda r: True), ("without psoriasis, atopic dermatitis, lung fibrosis", lambda r: not skin(r) and not fib(r)), ("same source, separate persons", lambda r: r["source"] == "same" and r["design"] == "groups"),
                             ("psoriasis, atopic dermatitis", skin), ("lung fibrosis, all", fib), ("lung fibrosis, new series", lambda r: fib(r) and r["set"] == "fibrosis"), ("TCGA", lambda r: r["set"] == "cancer"), ("CPTAC", lambda r: r["set"] == "cancer2"),
                             ("controls from donors", lambda r: r["source"] == "differs"), ("lesion against own tissue", lambda r: r["design"] == "pairs" and not r["kind"]), ("drugs that work, after / before", lambda r: r["kind"] == "drug"),
                             ("  skin", lambda r: r["kind"] == "drug" and r["cls"] in ("psoriasis", "atopic dermatitis")), ("  gut", lambda r: r["kind"] == "drug" and r["cls"] == "gut"), ("  obesity", lambda r: r["kind"] == "drug" and r["cls"] == "obesity"),
                             ("weak drugs and placebo, after / before", lambda r: r["kind"] in ("weak", "placebo"))):
                q = [r for r in ok if f(r)]
                if q:
                    rows.append(dict(reading="cell mix removed" if axes else "as measured", programme=prog, set=label, classes=len({r["cls"] for r in q}), **pooled(q)))
            for k in sorted({r["cls"] for r in ok}):
                cls.append(dict(reading="cell mix removed" if axes else "as measured", programme=prog, cls=k, **pooled([r for r in ok if r["cls"] == k])))
    R, S = pd.DataFrame(rows), pd.DataFrame(cls)
    R.to_csv(A.OUT / f"ungated{tag}.csv", index=False)
    S.to_csv(A.OUT / f"ungated_classes{tag}.csv", index=False)
    pd.set_option("display.width", 300, "display.max_columns", 60, "display.max_rows", 200, "display.max_colwidth", 52)
    show = ["reading", "programme", "set", "classes", "cohorts", "n_case", "n_control", "gain_control", "control_lo", "control_companion_q95", "gain_case", "case_lo", "case_companion_q95", "ratio", "ratio_lo", "ratio_hi", "difference", "diff_lo", "diff_hi", "p", "p_companion", "shift_h"]
    print(R[show].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
