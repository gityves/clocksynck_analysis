"""A627, post hoc (idea after seeing the table by tissue): is the loss in intensive care a matter of the organ or of the kind of cell?

Share kept by every kind of cell in every tissue (programme read in sudden deaths, at least 2 errors above 0). If the organ sets the loss, two kinds of cells of one tissue
deviate from the mean together (`organ`: mean product of their deviations); if the kind does, one kind deviates together in two tissues (`kind`). Both are variances of the true
shares; persons shared by the cells of a tissue add to `organ`, so the yardstick is the planted runs in which everything keeps 0.6 (`power627.py`, case even).

    python posthoc.py [--other icu]    # ../output/{other}_{organ_or_kind,by_tissue,own_clock}.csv

`own_clock`: the organ's own clock against the body's, relative to sudden deaths, mean over tissues (random effects).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize

OUT = Path(__file__).resolve().parents[1] / "output"
SPREAD = .2                                                                            # guess of the true spread of shares, for the weights only


def parts(t):
    t = t[(t.sudden_z >= 2) & (t.role != "other")]
    w = 1 / (t.se**2 + SPREAD**2)
    m = np.average(t.kept, weights=w)
    d, w = (t.kept - m).to_numpy(), w.to_numpy()
    same = lambda c: (t[c].to_numpy()[:, None] == t[c].to_numpy()[None]) & ~np.eye(len(t), dtype=bool)                                      # noqa: E731
    D, Wt = np.outer(d, d), np.outer(w, w)
    return dict(mean=m, organ=(D * Wt)[same("tissue")].sum() / Wt[same("tissue")].sum(), kind=(D * Wt)[same("cell")].sum() / Wt[same("cell")].sum(), n=len(t))


def mean(x, s):
    """Random-effects mean (Paule-Mandel, Hartung-Knapp error)."""
    q = lambda t: ((x - np.average(x, weights=1 / (s**2 + t))) ** 2 / (s**2 + t)).sum() - (len(x) - 1)                                       # noqa: E731
    w = 1 / (s**2 + (optimize.brentq(q, 0, 10) if q(0) > 0 else 0))
    m = np.average(x, weights=w)
    return m, np.sqrt((w * (x - m) ** 2).sum() / (len(x) - 1) / w.sum())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--other", default="icu")
    a = ap.parse_args()
    pd.set_option("display.width", 220)
    t = pd.read_csv(OUT / f"{a.other}_tissues.csv")
    r = pd.read_csv(OUT / f"power_{a.other}_runs.csv")
    r = r[r.level == "tissue x cell"]
    real = parts(t)
    base = pd.DataFrame([dict(case=c, seed=s, **parts(q)) for (c, s), q in r.groupby(["case", "seed"])])
    out = [dict(what="intensive care" if a.other == "icu" else a.other, **real)]
    for c, q in base.groupby("case"):
        out.append(dict(what=f"planted: {c}", **q[["mean", "organ", "kind", "n"]].mean(), organ_max=q.organ.max(), kind_max=q.kind.max(), runs=len(q),
                        organ_p=(1 + (q.organ >= real["organ"]).sum()) / (len(q) + 1), kind_p=(1 + (q.kind >= real["kind"]).sum()) / (len(q) + 1)))
    out = pd.DataFrame(out)
    out.to_csv(OUT / f"{a.other}_organ_or_kind.csv", index=False)
    print(out.round(4).to_string())
    q = t[(t.sudden_z >= 2) & (t.role != "other")].assign(w=lambda x: 1 / (x.se**2 + .01))
    s = q.assign(k=q.w * q.kept).groupby("tissue").agg(k=("k", "sum"), w=("w", "sum"), kinds=("cell", "size"), low=("kept", "min"), high=("kept", "max"))
    s["kept"] = s.k / s.w
    c = pd.read_csv(OUT / f"{a.other}_clock.csv").set_index("tissue")
    s = s.join(c[["kept", "se"]].rename(columns=dict(kept="own_clock", se="own_clock_se")))
    s = s.drop(columns=["k", "w"]).sort_values("kept")
    s.to_csv(OUT / f"{a.other}_by_tissue.csv")
    print(s.round(2).to_string())
    print("outputs against the organ's own clock:", s.dropna()[["kept", "own_clock"]].corr(method="spearman").iloc[0, 1].round(2))
    c = c.dropna()
    m, se = mean(c.kept.to_numpy(), c.se.to_numpy())
    pd.DataFrame([dict(kept=m, se=se, tissues=len(c), low=c.kept.min(), high=c.kept.max(), hours=c.hours.abs().median())]).to_csv(OUT / f"{a.other}_own_clock.csv", index=False)
    print("own clock against the body's:", round(m, 2), "+-", round(se, 2), "in", len(c), "tissues; hours apart, median", round(c.hours.abs().median(), 2))
