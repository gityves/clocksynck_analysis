"""A622, POST HOC (after the scoring of H622.1 to H622.6): three questions the results raise.

    python posthoc.py      # ../output/posthoc_{genes,bmal1,hours}.csv

genes: does the rhythm shrink where one given clock gene is lower or higher (sign kept; H622.3 used the size of the change of all)?
bmal1: size of the rhythm in the cohorts where BMAL1 is clearly lower, unchanged or clearly higher.
hours: which difference in the hour of biopsy would change clock genes as much more than other genes as disease does (H622.4)?"""
import warnings

import hour_shift as T
import numpy as np
import pandas as pd
import rhythm_level as RL
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
K, S, OUT = RL.K, RL.S, RL.OUT
R, V, L, widen = RL.load()
rng = np.random.default_rng([RL.SEED, 60])

rows = []
for g in V[0]["genes"]:
    k = [i for i, v in enumerate(V) if g in v["genes"]]
    d = np.array([V[i]["d"][V[i]["genes"].index(g)] for i in k])
    F = RL.Fit(L[k], [R[i]["design"] for i in k])
    top = np.quantile(np.abs(d), .9)
    o = F.read(-d / top, widen)                                           # positive x: the gene is lower in disease
    z = np.array([F.read(F.exchanged(-d / top, rng), widen)["z"] for _ in range(1000)])
    rows.append(dict(gene=g, cohorts=len(k), lower_in=np.mean(d < 0), size_where_lower=np.exp(o["b"]), limit_low=np.exp(o["lower"]), limit_high=np.exp(o["upper"]), p=(1 + np.sum(np.abs(z) >= abs(o["z"]))) / 1001))
G = pd.DataFrame(rows)
G["p_holm"] = S.holm(G.p)
G.to_csv(OUT / "posthoc_genes.csv", index=False)

tau = RL.Fit(L, [r["design"] for r in R]).tau
weights = np.eye(len(K.TAU))[int(np.argmin(np.abs(K.TAU - tau)))]
rows = []
for g in ("ARNTL", "PER2", "NR1D1"):
    z = np.array([v["d"][v["genes"].index(g)] / np.sqrt(v["v"][v["genes"].index(g)]) if g in v["genes"] else np.nan for v in V])
    for name, k in (("clearly lower", z < -1.96), ("not clearly changed", np.abs(z) <= 1.96), ("clearly higher", z > 1.96)):
        e = np.exp(K.own_limits(K.disease(L[k], weights), widen))
        rows.append(dict(gene=g, change=name, cohorts=int(k.sum()), size=e[0], lower=e[1], upper=e[2]))
B = pd.DataFrame(rows)
B.to_csv(OUT / "posthoc_bmal1.csv", index=False)

# excess of the clock genes over matched sets, in hours between the biopsies of the two groups
m = np.array([v["sets"].mean() for v in V])
x = np.array([v["D2"] for v in V]) - m
a = [((T.a[v["genes"]].to_numpy() / np.abs(v["raw"] / v["d"])) ** 2).mean() / 2 for v in V]                      # D^2 of a one-radian-like step: times (2 sin(pi d / 24))^2
hours = lambda e, s: brentq(lambda h: s * (2 * np.sin(np.pi * h / 24)) ** 2 - e, 0, 12) if 0 < e < 4 * s else (0.0 if e <= 0 else np.nan)      # noqa: E731
boot = [hours(x[i].mean(), np.mean(np.array(a)[i])) for i in rng.integers(0, len(x), (2000, len(x)))]
noise = np.array([np.mean([(v["null"][b] ** 2 - v["v"]).mean() / a_ for v, a_ in zip(V, m) if a_ > 0]) for b in range(2000)])               # sampling error that the clock genes of a person share, on the scale of H622.4
H = pd.DataFrame([dict(D2_clock=np.mean([v["D2"] for v in V]), D2_matched=m.mean(), excess=x.mean(), hours=hours(x.mean(), np.mean(a)), hours_low=np.nanquantile(boot, .025), hours_high=np.nanquantile(boot, .975), shared_sampling_error_sd=noise.std())])
H.to_csv(OUT / "posthoc_hours.csv", index=False)
pd.set_option("display.width", 200, "display.max_columns", 20)
print(G.round(3).to_string(index=False), "\n", B.round(3).to_string(index=False), "\n", H.round(3).to_string(index=False))
