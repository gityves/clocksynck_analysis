"""A572, POST HOC diagnosis: why does the endothelium of pancreatic tumours read "not a clock"? output/why_paad.csv"""
import warnings

import a572 as M
import numpy as np
import pandas as pd
import why_fetal as W

A, R = M.A, M.R
warnings.filterwarnings("ignore")
A.limit_threads(1)
A.unit = W.add
A.CANCERS = ["PAAD", "KIRC", "OV", "COAD", "LUAD"]
for _ in A.tumours(0, np.random.default_rng(0)):
    pass
rows, G, full = [], list(R.GENES), slice(None)
order = np.argsort(A.PEAK)
for name, (y, codes, *_) in W.UNITS.items():
    if not name.startswith("endothelium"):
        continue
    f = len(y) - len(np.unique(codes))
    C = y.T @ y / f
    T, clock, rival = M.T_of(C, f)
    S = clock[2][0]
    sd = np.sqrt(np.diag(C))
    c, m = C / np.outer(sd, sd), R.MORNING
    b = c[np.ix_(m, ~m)].mean()
    w = lambda k: (c[np.ix_(k, k)].sum() - k.sum()) / (k.sum() * (k.sum() - 1))  # noqa: E731
    ev = np.sqrt(np.maximum(np.linalg.eigvalsh(S[:2, :2]), 0))
    print(f"\n{name} n {len(y)} strata {len(np.unique(codes))} T {T[0]:.2f} | r morning-morning {w(m):.2f} evening-evening {w(~m):.2f} between {b:.2f} | state SD long {ev[1]:.2f} short {ev[0]:.2f} common {S[2,2]**.5:.2f}")
    for g in order:
        k = np.arange(14) != g
        own, opp = k & (m == m[g]), m != m[g]
        q = dict(unit=name, gene=G[g], peak=A.PEAK[g], morning=m[g], sd=sd[g], noise_clock=clock[3][0][g] ** .5, r_own=c[g, own].mean(), r_opposite=c[g, opp].mean(), T=T[0], T_without=M.T_of(C[np.ix_(k, k)], f, k)[0][0])
        rows.append(q)
    d = pd.DataFrame(rows).query("unit == @name")
    print(d.drop(columns="unit").round(2).to_string(index=False))
    if "PAAD" in name:
        print(pd.DataFrame(c[np.ix_(order, order)], np.array(G)[order], np.array(G)[order]).round(2).to_string())
        keep = np.array([True] * 14)
        for s in range(5):
            z = M.read(y, codes, np.random.default_rng(s), 999)
            print({a: round(float(v), 3) for a, v in z.items()})
        jack = [M.T_of(A.centre(np.delete(y, i, 0), np.delete(codes, i))[0].T @ A.centre(np.delete(y, i, 0), np.delete(codes, i))[0] / (f - 1), f - 1)[0][0] for i in range(len(y))]
        print("leave one patient out T: min %.2f median %.2f max %.2f, share > 0: %.2f" % (min(jack), np.median(jack), max(jack), np.mean(np.array(jack) > 0)))
pd.DataFrame(rows).to_csv(M.OUT / "why_paad.csv", index=False)
print("\nT <= 0 & p_tol < .05, by whether separate arms are rejected too")
for f, q in (("units", None), ("confirm", "kind"), ("dev", "kind"), ("sim", "kind"), ("fresh", "kind")):
    d = pd.read_csv(M.OUT / f"{f}.csv")
    if "V3" not in d:
        d = M.calls(d)
    no = d[d.V3 == "not a clock"]
    both = no[(no.p_rival < .05) & (no.p_shuffle < .05)]
    print(f, len(d), "not a clock", len(no), "both rejected", len(both), both[q].value_counts().to_dict() if q and q in both else both.iloc[:, :6].round(3).to_dict("records"), "| not a clock by kind", no[q].value_counts().to_dict() if q and q in no else "")
