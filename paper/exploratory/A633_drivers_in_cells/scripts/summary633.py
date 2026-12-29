"""A633: tables from the planted runs of `power633.py` -> ../output/power_false.csv (false calls), ../output/power.csv (how often a planted cue is found, its rank, whether the pattern is named)."""
import drivers633 as D  # sets the paths
import numpy as np
import pandas as pd

import power633 as W

TESTS = ("p_scatter", "p_size", "p_both")


def load():
    r = pd.read_parquet(D.DATA / "tmp/a633_power_runs.parquet")
    r["size"] = r.case.map({i: c[2] for i, c in enumerate(W.CASES)})
    r["kind"] = np.where(r.reading.str.startswith("list "), "list", "factor")
    return r


def kinds(p):
    return p if p == "everywhere" else p.split(":")[0]


def false(r):
    """No cue planted (case 0): share of readings called per pattern; and share of runs with at least one call among the cue readings."""
    n, out = r[r.case == 0], []
    for (p, k), g in n.groupby(["pattern", "kind"]):
        out.append(dict(pattern=p, kind=k, runs=g.seed.nunique(), **{f"{t} < {a}": (g[t] < a).mean() for t in TESTS for a in (.05, .01)}))
    return pd.DataFrame(out)


def found(r):
    out = []
    for c, g in r[r.case > 0].groupby("case"):
        pat, f, size = W.CASES[c]
        h = g[(g.pattern == pat)]
        me = h[h.reading == f]
        same = h[h.kind == ("list" if f.startswith("list ") else "factor")]
        rank = same.assign(rank=same.groupby("seed").p_both.rank(method="min")).query("reading == @f")["rank"]
        other = g[(g.reading == f) & (g.pattern != pat)]
        best = g[g.reading == f].sort_values("p_both").groupby("seed").pattern.first()
        out.append(dict(planted=pat, factor=f, size=size, runs=len(me), **{f"{t} < {a}": (me[t] < a).mean() for t in TESTS for a in (.05, .01, .001)}, median_z=me.z.median(), median_rank=rank.median(), of=same.reading.nunique(), first=(rank == 1).mean(), top5=(rank <= 5).mean(), pattern_named=(best == pat).mean(), other_patterns=(other.p_both < .05).mean()))
    return pd.DataFrame(out)


if __name__ == "__main__":
    r = load()
    f, p = false(r), found(r)
    f.round(3).to_csv(D.OUT / "power_false.csv", index=False)
    p.round(3).to_csv(D.OUT / "power.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
    print(f.round(3).to_string(index=False))
    print(p.round(2).to_string(index=False))
