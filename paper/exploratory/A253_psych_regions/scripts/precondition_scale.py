"""Erratum of A253 (2026-12-23): its precondition P253.0 (controls only) with GSE102556 on the right scale.

The deposited table of GSE102556 is linear FPKM; `compute_a253.load` took it for log FPKM. Everything else is the registered code: same
statistic, seeds, permutations and gene sets. Read here: ln(FPKM as approximate counts + 1), as the count cohorts. No case is read.

    python precondition_scale.py     # output/precondition_right_scale.csv
"""
import sys

import numpy as np
import pandas as pd

import compute_a253 as A
from clocksync import inputs

registered = A.load


def load(acc):
    y, meta = registered(acc)
    if acc == "GSE102556":  # the cache holds FPKM x ln 2
        y = np.log(inputs.to_counts(y / np.log(2.0), "fpkm")[0] + 1.0).astype(np.float32)
    return y, meta


def main():
    out = []
    for name, loader in (("as registered", registered), ("GSE102556 on the right scale", load)):
        A.load = loader
        coh = {a: A.Cohort(a) for a in A.COHORTS}
        ctrl = {a: coh[a].g == "control" for a in A.COHORTS}
        w = np.array([ctrl[a].sum() for a in A.COHORTS], float)

        def pooled(states, perm=None):
            r = [A.R_of(A.group_stats(states[a], ctrl[a], coh[a].pairs, None if perm is None else perm[a])) for a in A.COHORTS]
            return float(np.sum(w * r) / w.sum()), r

        states = {a: coh[a].Z(A.WF) for a in A.COHORTS}
        observed, each = pooled(states)
        rng = np.random.default_rng([A.SEED, 1])
        null = np.array([pooled(states, {a: [rng.permutation(int(ctrl[a].sum())) for _ in coh[a].regions] for a in A.COHORTS})[0] for _ in range(2000)])
        row = dict(run=name, R_control=observed, p=A.p_up(null, observed), **{f"R_{a}": x for a, x in zip(A.COHORTS, each)})
        for kind, tag in (("matched", 3), ("responsive", 4)):
            sets = {a: coh[a].pseudo(kind, A.N_SETS, tag) for a in A.COHORTS}
            values = np.array([pooled({a: coh[a].Z(sets[a][j]) for a in A.COHORTS})[0] for j in range(A.N_SETS)])
            row |= {f"{kind}_q95": float(np.quantile(values, 0.95)), f"p_{kind}": A.p_up(values, observed)}
        row["passes"] = bool(row["p"] < 0.05 and observed > row["matched_q95"] and observed > row["responsive_q95"])
        out.append(row)
        print(pd.Series(row).to_string(), flush=True)
    pd.DataFrame(out).to_csv(A.OUT / "precondition_right_scale.csv", index=False)


if __name__ == "__main__":
    main()
