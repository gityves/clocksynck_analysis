"""A556 post hoc 2 (2026-12-22, exploratory; user's question): which compartments carry a clock pattern, how strong it is, and what
the match of fetal and maternal macrophages is made of. Output: ../output/posthoc/{strength,macrophage_genes,macrophage_adjusted}.csv

Strength = organised clock-plane variance tr O (what the covariances of the clock genes add beyond each gene's own variance, counting
noise included in the latter), within library; not inflated by low counts, unlike the total variance.
"""
import numpy as np
import pandas as pd

import a556 as A
import clocksync as cs
from clocksync._core.pattern import likelihood_test
from clocksync.extra.organised import organised_variance
from clocksync.paired import pseudo_waveforms

t = pd.read_pickle(A.DATA / "pseudobulk.pkl")
w, out = cs.gtex(), A.OUT / "posthoc"
core = w.drop(["PER1", "PER2", "NR1D1"])
one_hot = lambda x: pd.get_dummies(x.library).to_numpy(float)


def organised(x, wave, rng, n=200):
    o = organised_variance(x[list(wave.genes)], x.depth.to_numpy(float), wave, one_hot(x), strata=pd.factorize(x.library)[0], n_perm=n, rng=rng)
    return np.trace(o.S_r - o.S_p), o


rows = []
for k, c in enumerate(A.COMPARTMENTS):
    x = t[t.compartment == c]
    x = x[x.groupby("library").library.transform("size") >= 2].reset_index(drop=True)
    rng = np.random.default_rng([A.SEED, 20, k])
    size, o = organised(x, w, rng, 2000)
    boot = []
    groups = [g.index.to_numpy() for _, g in x.groupby("library")]
    for _ in range(200):  # half samples of libraries' pregnancies are too small: jackknife-like draw of libraries
        pick = [groups[i] for i in rng.integers(0, len(groups), len(groups))]
        y = pd.concat([x.loc[g].assign(library=f"L{i}") for i, g in enumerate(pick)], ignore_index=True)
        boot.append(organised(y, w, rng, 30)[0])
    s = x.assign(stratum=x.library)
    r = dict(compartment=c, n=len(x), clock_counts=x[list(w.genes)].sum(axis=1).median(), LR_p=likelihood_test(s, w, 2000, rng)["p"],
             LR_p_core=likelihood_test(s, core, 2000, rng)["p"], strength=size, lo90=np.quantile(boot, 0.05), hi90=np.quantile(boot, 0.95),
             p_strength=o.p1, R1=o.R1, strength_core=organised(x, core, rng, 500)[0])
    genes = [g for g in t.columns[6:] if g in w.genes or x[g].mean() >= 1]
    mean = pd.Series(np.log((x[genes].to_numpy(float) / x.depth.to_numpy(float)[:, None]).mean(0)), index=genes)
    for tag, kind in enumerate(("matched", "responsive_broad")):
        v = [organised(x, q, rng, 30)[0] for q in pseudo_waveforms(mean, 200, np.random.default_rng([A.SEED, 21, k, tag]), w, kind=kind)]
        r[f"{kind}_percentile"] = np.mean(np.array(v) < size)
    rows.append(r)
T = pd.DataFrame(rows)
T.to_csv(out / "strength.csv", index=False)
print(T.round(3).T.to_string(header=False), "\n")

# what the macrophage match is made of
p = A.Pairs(t, "macro_F", "myeloid_M")
P = p.permutations(5000, np.random.default_rng([A.SEED, 22]))
Q = lambda y: y - p.design @ np.linalg.lstsq(p.design, y, rcond=None)[0]
lf = lambda x, g: np.log((x[g].to_numpy(float) + 0.5) / x.depth.to_numpy(float)[:, None])
rows = []
for g in w.genes:
    a, b = Q(lf(p.A, [g]))[:, 0], Q(lf(p.B, [g]))[:, 0]
    c = lambda a, b: (a * b).sum(-1) / np.sqrt((a ** 2).sum(-1) * (b ** 2).sum(-1))
    rows.append(dict(gene=g, corr=c(a, b), p=(1 + (c(a, b[P]) >= c(a, b)).sum()) / 5001, r_without=A.coherence(p.z(p.A, w.drop([g])), p.z(p.B, w.drop([g])))))
G = pd.DataFrame(rows)
G.to_csv(out / "macrophage_genes.csv", index=False)
print(G.round(3).to_string(index=False))
expressed = [g for g in t.columns[6:] if p.A[g].median() >= 20 and p.B[g].median() >= 20]
a, b = Q(lf(p.A, expressed)), Q(lf(p.B, expressed))
all_r = pd.Series((a * b).sum(0) / np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0)), index=expressed)
print("genes", len(expressed), "median same-pregnancy correlation", round(all_r.median(), 3), "| top:", all_r.nlargest(15).round(2).to_dict())

d = A.labels()
d = d[d.pregnancy.isin(p.ids)]
def score(x, genes): return Q(lf(x, [g for g in genes if g in x])).mean(1)
early = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "ATF3", "IER2", "DUSP1", "HSPA1A", "HSPA1B", "DNAJB1", "NR4A1"]
gc = ["FKBP5", "TSC22D3", "ZBTB16", "PER1", "KLF9", "DUSP1", "SGK1", "MT2A"]
def share(origin, clusters, within):
    q = d[(d.Origin2 == origin) & d.cluster.isin(within)]
    return Q(q.groupby("pregnancy").cluster.apply(lambda v: v.isin(clusters).mean()).reindex(p.ids).to_numpy(float)[:, None])[:, 0]
mac = (7, 8, 10, 18, 21)
cov = {"depth": [Q(np.log(x.depth.to_numpy(float))[:, None])[:, 0] for x in (p.A, p.B)], "dissociation genes": [score(p.A, early), score(p.B, early)],
       "glucocorticoid genes": [score(p.A, gc[:3]), score(p.B, gc[:3])], "cell mix": [share("F", (8,), (7, 8, 18, 21)), share("M", (10,), mac)]}
za, zb = p.z(p.A, w), p.z(p.B, w)
rows = [dict(adjusted_for="nothing", r=A.coherence(za, zb), p=(1 + (A.coherence(za, zb[P]) >= A.coherence(za, zb)).sum()) / 5001)]
for name, c in list(cov.items()) + [("all four", sum(cov.values(), []))]:
    X = np.column_stack(c)
    f = lambda z: z - X @ np.linalg.lstsq(X.astype(complex), z, rcond=None)[0]
    u, v = f(za), f(zb)
    both = A.coherence(*[np.array(c[0]), np.array(c[1])]) if len(c) == 2 else np.nan
    rows.append(dict(adjusted_for=name, r=A.coherence(u, v), p=(1 + (A.coherence(u, v[P]) >= A.coherence(u, v)).sum()) / 5001, covariate_match_F_M=both))
D = pd.DataFrame(rows)
D.to_csv(out / "macrophage_adjusted.csv", index=False)
print(D.round(3).to_string(index=False))
