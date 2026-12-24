"""A597: do two cohorts hold the same samples? Genes centred within each cohort; samples of different cohorts of one organ correlated.
Unrelated samples correlate near 0, a sample deposited twice near 1, also after another normalisation.

    python shared_samples.py      # ../output/shared_samples.csv: pairs of cohorts with at least one pair of samples above 0.8
"""
import json
import sys
import warnings
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"
LIMIT = 0.8


def profiles(bundle):
    x, kind = pd.read_parquet(ROOT / bundle / "expr.parquet"), json.loads((ROOT / bundle / "bundle.json").read_text())["kind"]
    x = x.loc[:, ~x.columns.duplicated()].astype(np.float32)
    if kind in ("counts", "tpm"):
        x = np.log(x.div(x.sum(1), axis=0) * 1e6 + 1)
        x = x.loc[:, x.median() > 1]
    x = x.loc[:, x.notna().all()]
    x = x - x.mean()
    return x.loc[:, x.std() > 0]


def main():
    limit_threads(4)
    warnings.filterwarnings("ignore")
    old = {}
    for s in ("first", "second", "third", "fibrosis"):
        for c in A.SETS[s][0]:
            if c["gtex"]:
                old[c["bundle"]] = c["gtex"].split(" - ")[0]
    new = {c["bundle"]: c["gtex"].split(" - ")[0] for c in K.new_cohorts(ROOT)}
    P = {b: profiles(b) for b in {**old, **new}}
    rows = []
    for organ in sorted(set(new.values())):
        group = [b for b in {**old, **new} if {**old, **new}[b] == organ]
        for a, b in combinations(group, 2):
            if a not in new and b not in new:
                continue
            g = P[a].columns.intersection(P[b].columns)
            if len(g) < 1000:
                continue
            u, v = (P[k][g].to_numpy() for k in (a, b))
            u, v = ((w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True) for w in (u, v))
            r = u @ v.T / len(g)
            rows.append(dict(organ=organ, a=a, b=b, genes=len(g), n_a=len(u), n_b=len(v), top=float(r.max()), shared_a=int((r.max(1) > LIMIT).sum()), shared_b=int((r.max(0) > LIMIT).sum())))
    T = pd.DataFrame(rows).sort_values("top", ascending=False)
    T.to_csv(OUT / "shared_samples.csv", index=False)
    print(len(new), "new cohorts,", len(T), "pairs of cohorts compared")
    print(T[(T.top > 0.6)].round(3).to_string(index=False))
    print("next highest", T.top[T.top <= 0.6].max())


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    main()
