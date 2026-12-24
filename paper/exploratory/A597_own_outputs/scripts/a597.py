"""A597 (registered in paper/docs/registered_experiments.md): in disease, do a tissue's own outputs lose their link to the clock while the
outputs shared between organs keep it? Cohorts not read before; `ungated.py --cohorts new` (A582) gives the terms.

    python ../../A597_own_outputs/scripts/shared_samples.py                          # cohorts that hold samples of earlier ones are left out
    python ../../A582_disease_outputs/scripts/ungated.py score --cohorts new
    python a597.py                                                                   # ../output/{tests,cohorts}.csv
"""
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
import ungated as U  # noqa: E402

OUT = HERE.parents[1] / "output"


def readable(T, prog):
    return [r for r in T if r["programme"] == prog and r["pool"] and min(r["rel"]) >= A.MIN_REL]


def log_ratio(R, key):
    """Log of the pooled gain ratio case / control over the resampled ("boot") or relabelled ("null") sums; negative gains -> floor."""
    w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / r["s"].mean() for r in R])
    g = sum(k * r[f"p_{key}"].real for k, r in zip(w, R)) / sum(k * r[f"s_{key}"] for k, r in zip(w, R))
    return np.log(np.maximum(g[0], 1e-3) / np.maximum(g[1], 1e-3))


def main():
    rows, cohorts = [], []
    for axes, reading in ((0, "as measured"), (10, "cell mix removed")):
        T = pickle.load(open(A.OUT / f"ungated_terms{'_axes10' if axes else ''}_new.pkl", "rb"))
        R = {p: readable(T, p) for p in ("shared", "tissue")}
        P = {p: U.pooled(R[p]) for p in R}
        N = {p: log_ratio(R[p], "null") for p in R}
        B = {p: log_ratio(R[p], "boot") for p in R}
        lr = {p: np.log(P[p]["ratio"]) for p in R}
        for p, name in (("tissue", "H597.1" if axes == 0 else "H597.2"), ("shared", "H597.3")):
            one = (1 + np.sum(N[p] <= lr[p])) / (1 + len(N[p]))
            rows.append(dict(test=name, reading=reading, what="own outputs" if p == "tissue" else "shared outputs", **{k: P[p][k] for k in ("cohorts", "n_case", "n_control", "gain_control", "gain_case", "ratio", "ratio_lo", "ratio_hi")},
                             p_one_sided=one, p_companion=P[p]["p_companion"], shift_h=P[p]["shift_h"], passed=bool(one < .05 and P[p]["p_companion"] <= .05) if p == "tissue" else bool(P[p]["ratio_lo"] > .8)))
        both = {r["name"] for r in R["shared"]} & {r["name"] for r in R["tissue"]}
        Q = {p: [r for r in R[p] if r["name"] in both] for p in R}
        d = np.log(U.pooled(Q["tissue"])["ratio"]) - np.log(U.pooled(Q["shared"])["ratio"])
        nd, bd = log_ratio(Q["tissue"], "null") - log_ratio(Q["shared"], "null"), log_ratio(Q["tissue"], "boot") - log_ratio(Q["shared"], "boot")
        rows.append(dict(test="H597.4", reading=reading, what="own / shared", cohorts=len(both), ratio=np.exp(d), ratio_lo=np.exp(np.quantile(bd, .025)), ratio_hi=np.exp(np.quantile(bd, .975)),
                         p_one_sided=(1 + np.sum(nd <= d)) / (1 + len(nd)), passed=bool((1 + np.sum(nd <= d)) / (1 + len(nd)) < .05)))
        for p in R:
            for r in (r for r in T if r["programme"] == p):
                g = r["p"][:, 0].real / r["s"]
                cohorts.append(dict(reading=reading, programme=p, name=r["name"], cls=r["cls"], design=r["design"], source=r["source"], n_case=r["n_case"], n_control=r["n_control"], clock_rel_case=r["rel"][0], clock_rel_control=r["rel"][1],
                                    clock_read=min(r["rel"]) >= A.MIN_REL, gain_case=g[0], gain_control=g[1]))
    Q = pd.DataFrame(rows)
    Q.to_csv(OUT / "tests.csv", index=False)
    pd.DataFrame(cohorts).to_csv(OUT / "cohorts.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print(Q.round(3).to_string(index=False))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    main()
