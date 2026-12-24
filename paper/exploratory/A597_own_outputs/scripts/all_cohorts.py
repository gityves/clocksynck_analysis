"""A597, POST HOC (2026-12-24, after the registered tests): both sets of disease cohorts together (A582 + A597), and by class. The first set chose the
hypothesis, so the estimate over both leans towards it; the new set alone is the test.

    python all_cohorts.py      # ../output/{all_pooled,all_classes}.csv
"""
import pickle

import a597 as T5  # sets the paths
import numpy as np
import pandas as pd

import a582 as A
import ungated as U

SKIN_FIBROSIS = {"psoriasis", "atopic dermatitis", "lung fibrosis"}


def main():
    rows, classes = [], []
    for axes, reading in ((0, "as measured"), (10, "cell mix removed")):
        s = "_axes10" if axes else ""
        old, new = (pickle.load(open(A.OUT / f"ungated_terms{s}{x}.pkl", "rb")) for x in ("", "_new"))
        for p, what in (("shared", "shared outputs"), ("tissue", "own outputs")):
            o, n = T5.readable(old, p), T5.readable(new, p)
            for name, R in (("first set (A582)", o), ("new set (A597)", n), ("both", o + n), ("both, one estimate per class", None), ("both, without inflamed skin and lung fibrosis", [r for r in o + n if r["cls"] not in SKIN_FIBROSIS]),
                            ("both, controls collected like the cases, separate persons", [r for r in o + n if r["source"] == "same" and r["design"] == "groups"])):
                if R is None:
                    continue
                P = U.pooled(R)
                rows.append(dict(reading=reading, what=what, cohorts_of=name, **{k: P[k] for k in ("cohorts", "n_case", "n_control", "gain_control", "gain_case", "ratio", "ratio_lo", "ratio_hi", "p", "p_companion", "shift_h") if k in P}))
            g = {}
            for r in o + n:
                g.setdefault(r["cls"], []).append(r)
            for c, R in g.items():
                P = U.pooled(R)
                classes.append(dict(reading=reading, what=what, cls=c, new=sum(r in n for r in R) if False else sum(any(r is q for q in n) for r in R), **{k: P[k] for k in ("cohorts", "n_case", "n_control", "gain_control", "gain_case", "ratio", "ratio_lo", "ratio_hi", "p", "shift_h") if k in P}))
    Q, K = pd.DataFrame(rows), pd.DataFrame(classes)
    Q.to_csv(T5.OUT / "all_pooled.csv", index=False)
    K.to_csv(T5.OUT / "all_classes.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_rows", 300)
    print(Q.round(3).to_string(index=False))
    print(K.sort_values(["reading", "what", "cls"]).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
