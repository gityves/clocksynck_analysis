"""POST HOC (2026-12-23, user's question): how much do the 15 psoriasis series differ, and what sets GSE13355 apart?

Per series (9 of A347, 6 of A451), 14 genes and core loop: offset with a patient bootstrap (90 %), strength of the
paired link |r|, variance of the states in each arm. Heterogeneity of the offsets (Cochran Q, bootstrap SE in hours).
14-minus-core paired difference per set (shared patient bootstraps). Pooled held-out offset without each series.
Offset without each clock gene; per-gene lesional change and SD.  Outputs: ../output/posthoc_gse13355/*.csv
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a347 as M  # noqa: E402
import a451 as H  # noqa: E402
from clocksync import paired as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

limit_threads(4)
OUT = M.OUT / "posthoc_gse13355"
OUT.mkdir(parents=True, exist_ok=True)
NB = 2000
sets = {"discovery": M.pairs_all("psoriasis", M.builder()), "heldout": H.pairs_all(H.builder())}
W = {"discovery": pd.read_csv(M.OUT / "score/per_series.csv").query("disease == 'psoriasis'"),
     "heldout": pd.read_csv(M.OUT / "a451/score/per_series.csv")}
rng = np.random.default_rng([347, 13355])


def z_of(p, i=None):
    q = p if i is None else tuple(x[i] for x in p)
    return M.ccorr_draws(*q, np.zeros((1, len(q[0])), bool))[0]


rows, pooled, paired, loo, genes = [], [], [], [], []
for s, data in sets.items():
    B, Z, w = {}, {}, {}
    idx = {k: rng.integers(0, len(v[0]), (NB, len(v[0]))) for k, v in data.items()}
    for ro, wf in M.READOUTS.items():
        for k, d in data.items():
            p = M.complex_pairs(*d, wf)
            Z[ro, k] = z_of(p)
            B[ro, k] = np.array([z_of(p, i) for i in idx[k]])
            w[ro, k] = float(W[s].query("series == @k and readout.astype('str') == @ro").weight.iloc[0])
            o = np.angle(Z[ro, k]) * P.HOURS
            b = M.wrap(np.angle(B[ro, k]) * P.HOURS - o)
            lo, hi = o + np.quantile(b, [.05, .95])
            va, vb = (np.sum(abs(x) ** 2) / (len(x) - 1) for x in (p[0], p[2]))
            iso = [abs(np.sum(x ** 2)) / np.sum(abs(x) ** 2) for x in (p[0], p[2])]
            rows.append(dict(set=s, readout=ro, series=k, n=len(d[0]), offset_h=o, lo90=lo, hi90=hi, se_h=b.std(),
                             link_r=abs(Z[ro, k]), var_lesional=va, var_uninvolved=vb, line_lesional=iso[0],
                             line_uninvolved=iso[1]))
        ks = list(data)
        for drop in [None] + ks:
            use = [k for k in ks if k != drop]
            o = np.angle(sum(w[ro, k] * Z[ro, k] for k in use)) * P.HOURS
            b = M.wrap(np.angle(sum(w[ro, k] * B[ro, k] for k in use)) * P.HOURS - o)
            pooled.append(dict(set=s, readout=ro, without=drop or "-", offset_h=o, lo90=o + np.quantile(b, .05),
                               hi90=o + np.quantile(b, .95)))
    zp = {ro: (sum(w[ro, k] * Z[ro, k] for k in data), sum(w[ro, k] * B[ro, k] for k in data)) for ro in M.READOUTS}
    D = M.wrap(np.angle(zp["14"][0] / zp["core"][0]) * P.HOURS)
    b = M.wrap(np.angle(zp["14"][1] / zp["core"][1]) * P.HOURS - D)
    paired.append(dict(set=s, diff_14_minus_core_h=D, lo90=D + np.quantile(b, .05), hi90=D + np.quantile(b, .95)))
    for k, (c, r, counts) in data.items():
        for g in M.WF14.genes if hasattr(M.WF14, "genes") else M.T.GENES:
            if g not in c:
                continue
            f = (lambda x: np.log((x[g] + .5) / x["depth"])) if counts and "depth" in c else (lambda x: x[g])
            try:
                a, u = f(c).to_numpy(float), f(r).to_numpy(float)
                genes.append(dict(set=s, series=k, gene=g, change=np.mean(a - u), sd_lesional=a.std(ddof=1),
                                  sd_uninvolved=u.std(ddof=1), r_pair=np.corrcoef(a, u)[0, 1]))
            except Exception as e:  # noqa: BLE001
                print(k, g, e)
R = pd.DataFrame(rows)
het = []
for ro in M.READOUTS:
    for name, x in [("discovery", R[(R.set == "discovery") & (R.readout == ro)]),
                    ("heldout", R[(R.set == "heldout") & (R.readout == ro)]), ("all 15", R[R.readout == ro]),
                    ("all but GSE13355", R[(R.readout == ro) & (R.series != "GSE13355")])]:
        v = 1 / x.se_h ** 2
        m = (v * x.offset_h).sum() / v.sum()
        Q = (v * (x.offset_h - m) ** 2).sum()
        k = len(x)
        tau2 = max(0, (Q - k + 1) / (v.sum() - (v ** 2).sum() / v.sum()))
        vr = 1 / (x.se_h ** 2 + tau2)
        het.append(dict(readout=ro, set=name, k=k, fixed_h=m, Q=Q, p=chi2.sf(Q, k - 1), I2=max(0, 1 - (k - 1) / Q),
                        tau_h=tau2 ** .5, random_h=(vr * x.offset_h).sum() / vr.sum(), random_se=vr.sum() ** -.5))
for n, t in dict(per_series=R, pooled=pd.DataFrame(pooled), paired=pd.DataFrame(paired),
                 heterogeneity=pd.DataFrame(het), genes=pd.DataFrame(genes)).items():
    t.to_csv(OUT / f"{n}.csv", index=False)
    if n != "genes":
        print(f"\n{n}\n" + t.round(3).to_string(index=False))
G = pd.DataFrame(genes)
for v in ("change", "sd_uninvolved", "r_pair"):
    print("\n" + v + "\n" + G.pivot(index="gene", columns="series", values=v).round(2).to_string())
