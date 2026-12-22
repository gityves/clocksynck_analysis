"""A556 post hoc (2026-12-22, after scoring; exploratory): gene-set companions, core loop and foreign RNA for the pairs that were
registered as descriptive, and the correlation excluded by the primary (inverted simulation at the real library sizes).
Output: ../output/posthoc/{pairs,excluded}.csv
"""
import numpy as np
import pandas as pd

import a556 as A
import clocksync as cs

t = pd.read_pickle(A.DATA / "pseudobulk.pkl")
w, out = cs.gtex(), A.OUT / "posthoc"
core = w.drop(["PER1", "PER2", "NR1D1"])
out.mkdir(parents=True, exist_ok=True)
rows = []
for k, (a, b) in enumerate([("macro_F", "myeloid_M"), ("decidual_M", "myeloid_M"), ("cyto_F", "stromal_F")]):
    p, r = A.Pairs(t, a, b), dict(pair=f"{a} x {b}")
    for name, wave in (("", w), ("core_", core)):
        x = A.test(p, wave, np.random.default_rng([A.SEED, 9, k]))[2]
        r |= {f"{name}r": x["r"], f"{name}p": x["p"]}
    genes = [g for g in t.columns[6:] if g in w.genes or (t.loc[t.compartment == a, g].mean() >= 1) and (t.loc[t.compartment == b, g].mean() >= 1)]
    x = t[t.compartment.isin([a, b])]
    mean = pd.Series(np.log((x[genes].to_numpy(float) / x.depth.to_numpy(float)[:, None]).mean(0)), index=genes)
    for tag, kind in enumerate(("matched", "responsive_broad")):
        c = np.array([A.coherence(p.z(p.A, s), p.z(p.B, s)) for s in A.pseudo_waveforms(mean, A.N_SETS, np.random.default_rng([A.SEED, 9, k, tag]), w, kind=kind)])
        r |= {f"{kind}_median": np.median(c), f"{kind}_q95": np.quantile(c, 0.95), f"{kind}_percentile": np.mean(c < r["r"])}
    if a.endswith("_F") and b.endswith("_M"):
        f, m = p.A, p.B
        cpm = lambda y, g: y[[h for h in g if h in y]].sum(axis=1) / y.depth * 1e6
        male = cpm(f, A.MALE) > 0.25 * cpm(f, A.MALE).quantile(0.9)
        r |= dict(males=int(male.sum()), xist_share_median=(cpm(f, ["XIST"]) / cpm(m, ["XIST"]))[male].median())
    rows.append(r)
T = pd.DataFrame(rows)
T.to_csv(out / "pairs.csv", index=False)
print(T.round(3).T.to_string(header=False))

p, rng = A.Pairs(t, *A.PRIMARY), np.random.default_rng([A.SEED, 10])
n, r_obs = len(p.ids), A.test(A.Pairs(t, *A.PRIMARY), w, np.random.default_rng(0))[2]["r"]
H = np.eye(n) - p.design @ np.linalg.pinv(p.design)
normal = lambda: (rng.normal(size=(4000, n)) + 1j * rng.normal(size=(4000, n))) / np.sqrt(2)
rows = []
for rho in np.arange(0, 0.71, 0.05):
    f, e = normal(), normal()
    rows.append(dict(true_correlation=rho, share_at_or_below_observed=np.mean(A.coherence(f @ H, (rho * f + np.sqrt(1 - rho ** 2) * e) @ H) <= r_obs)))
E = pd.DataFrame(rows)
E.to_csv(out / "excluded.csv", index=False)
print(E.round(3).to_string(index=False))
