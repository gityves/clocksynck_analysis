"""A633: power of the top-hit sets with thresholds read from planted runs without a cue (the p of `tophits633` counts donor noise twice). -> ../output/tophits_calibrated.csv
family: beats the largest of 156 factors in 95 % of runs without a cue; `narrow`: the same among five cue factors named in advance."""
import noise633 as N  # sets the paths; replaces T.CASES
import numpy as np
import pandas as pd

DATA, OUT = N.T.D.DATA / "tmp", N.T.D.OUT
FIVE = ["raw " + f for f in N.T.FIVE]


def power(r, cases, tag):
    r = r[(r.pattern == "everywhere") & r.reading.str.startswith("raw ")]
    n = r[r.case == 0]
    cut = {"single": n.z.quantile(.95), "narrow": n[n.reading.isin(FIVE)].groupby("seed").z.max().quantile(.95), "family": n.groupby("seed").z.max().quantile(.95)}
    out = []
    for c, g in r[r.case > 0].groupby("case"):
        pat, f, size, kind = cases[c]
        if pat != "everywhere" or kind == "list":
            continue
        me = g[g.reading == "raw " + f].z
        out += [dict(run=tag, truth=kind, size=size, factor=f, runs=len(me), **{k: (me > v).mean() for k, v in cut.items()})]
    o = pd.DataFrame(out)
    print(tag, "null runs", n.seed.nunique(), {k: round(v, 2) for k, v in cut.items()})
    return o


if __name__ == "__main__":
    first = [(None, None, 0, "")] + [(p, f, s, k) for s in (1.0, 2.0) for p, fs, k in ((N.T.W.EVERY, N.T.FIVE, "broad"), (N.T.W.EVERY, N.T.FIVE, "sharp"), (N.T.FIBRO, ("NR3C1", "HSF1"), "sharp"), (N.T.W.EVERY, ("list cortisol", "list heat"), "list")) for f in fs]
    a = power(pd.read_parquet(DATA / "a633_tophits_runs.parquet"), first, "plain")
    q = pd.read_parquet(DATA / "a633_noise_runs.parquet")
    b = [power(g, N.T.CASES, "noise run, " + m) for m, g in q.groupby("mean")]
    o = pd.concat([a, *b])
    o.round(3).to_csv(OUT / "tophits_calibrated.csv", index=False)
    print(o.groupby(["run", "truth", "size"])[["single", "narrow", "family"]].mean().round(2).to_string())
