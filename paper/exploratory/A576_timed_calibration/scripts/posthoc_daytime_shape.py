"""POST HOC (2026-12-23, after A576): swaps read in daytime against the same swaps read at all hours, and against the false shift predicted
from the two organs' own GTEx shapes (noise-free, A573). Pairs averaged over splits; persons of the two windows partly overlap."""
import sys
import numpy as np
import pandas as pd
import a576 as A
sys.path.insert(0, str(A.PAPER / "exploratory/A573_shape_margin/scripts"))
import a573 as B  # noqa: E402

r = A.table(A.OUT); r = r[r.kind == "swap"]
m = r.groupby(["window", "organ", "other"]).agg(d=("d", "mean"), sd=("d", "std"), se=("se", "mean")).reset_index()
x = m[m.window == "08-18 h"].merge(m[m.window == "all hours"], on=["organ", "other"], suffixes=("_day", "_all"))
shape = {k: B.arrays(A.cs.gtex(k).subset(B.GENES)) for k in sorted(set(x.organ))}
wf = B.SETS["14"]
def predicted(k, j):  # clocksync's sign: other organ (case) minus organ
    s = B.pair_shapes(shape[j], shape[k])
    return -(B.false_shift(*s, wf, (8, 18)) - B.false_shift(*s, wf, (0, 24)))
x["pred"] = [predicted(k, j) for k, j in zip(x.organ, x.other)]
x["gap"] = A.wrap(x.d_day - x.d_all)
brain = x.organ.str.startswith("Brain").astype(int) + x.other.str.startswith("Brain").astype(int)
rms = lambda v: round(float(np.sqrt(np.mean(np.square(v)))), 2)
for name, q in (("all pairs", x), ("body-body", x[brain == 0]), ("brain-body", x[brain == 1]), ("brain-brain", x[brain == 2])):
    b = np.sum(q.gap * q.pred) / np.sum(q.pred ** 2)
    print(name, len(q), "| gap median", round(q.gap.abs().median(), 2), "RMS", rms(q.gap), "q95", round(q.gap.abs().quantile(.95), 2), "| predicted RMS", rms(q.pred), "| r", round(np.corrcoef(q.gap, q.pred)[0, 1], 2),
          "slope", round(b, 2), "RMS after correction", rms(q.gap - q.pred))
o = x[brain == 0].assign(g=lambda v: v.gap.abs()).groupby("organ").agg(gap=("g", "mean")); o["signed"] = x[brain == 0].groupby("organ").gap.mean(); o["pred"] = x[brain == 0].groupby("organ").pred.mean()
print(o.sort_values("gap", ascending=False).round(2).to_string()); print("organ level r", round(np.corrcoef(o.signed, o.pred)[0, 1], 2))
organs = np.array(sorted(set(x.organ[brain == 0]))); q = x[brain == 0]; rng = np.random.default_rng(0); null = []
for _ in range(2000):  # shapes given to the wrong organs
    p = dict(zip(organs, rng.permutation(organs))); key = q.set_index(["organ", "other"]).pred
    null.append(np.corrcoef(q.gap, key.reindex(pd.MultiIndex.from_arrays([q.organ.map(p), q.other.map(p)])))[0, 1])
print("body-body r, p against shuffled organs", round((1 + np.sum(np.array(null) >= np.corrcoef(q.gap, q.pred)[0, 1])) / 2001, 3))
k = x[~x.organ.str.startswith("Skin") & ~x.other.str.startswith("Skin") & (brain == 0)]; print("body-body without skin: gap RMS", rms(k.gap), "predicted", rms(k.pred))
s = x[x.organ.str.startswith("Skin") & x.other.str.startswith("Skin")]; print("skin against skin", s[["organ", "other", "d_day", "d_all", "pred"]].round(2).to_string())
x.to_csv(A.OUT / "posthoc_daytime_shape.csv", index=False)
