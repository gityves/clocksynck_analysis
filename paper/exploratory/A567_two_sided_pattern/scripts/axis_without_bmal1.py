"""A567 post hoc (E): axis of the clock state read without ARNTL, and whether it predicts ARNTL's variation and r_B.

One phase and unequal synchrony predict: axis at ARNTL's crossing of its mean (3 h or 15 h in the reference) and a small ARNTL variance.
    python axis_without_bmal1.py    # output/axis_without_bmal1.csv
"""
import glob
import warnings

import a567 as A
import numpy as np
import pandas as pd
from time_of_day import adjusted, references

psi, amp = np.asarray(A.WF.psi), np.asarray(A.WF.amp)
rng = np.random.default_rng(5673)
K = A.GENES.index("ARNTL")


def axis(v, genes):
    X = np.c_[amp * np.cos(psi), amp * np.sin(psi)][genes]
    z = v[:, genes] @ X @ np.linalg.inv(X.T @ X)
    w, V = np.linalg.eigh(np.cov(z.T))
    return np.mod(np.arctan2(V[1, 1], V[0, 1]) * 24 / (2 * np.pi), 12), w[0] / w[1]


def expected(h, n=20000, noise=0.2):
    a, ph = np.exp(0.5 * rng.standard_normal(n)), (h + rng.standard_normal(n)) * 2 * np.pi / 24
    return A.r_b(a[:, None] * amp * np.cos(ph[:, None] - psi) + noise * rng.standard_normal((n, len(psi))))


def report(name, y):
    rows, sd = [], y.std(0)
    for label, genes in (("14 genes", np.arange(14)), ("without BMAL1", np.delete(np.arange(14), K)),
                         ("without BMAL1, CLOCK, NPAS2", np.array([i for i, g in enumerate(A.GENES) if g not in ("ARNTL", "CLOCK", "NPAS2")]))):
        est, ratio = axis(y, genes)
        dev = np.array([axis(y[rng.integers(len(y), size=len(y))], genes)[0] for _ in range(1000)])
        dev = (dev - est + 6) % 12 - 6
        rows.append(dict(unit=name, genes=label, n=len(y), axis_h=est, lo=est + np.quantile(dev, .05), hi=est + np.quantile(dev, .95), minor_over_major=ratio,
                         r_B=A.r_b(y), r_B_expected_at_axis=expected(est), sd_BMAL1=sd[K], sd_BMAL1_rank_of_14=int((sd > sd[K]).sum()) + 1))
    return rows


warnings.filterwarnings("ignore")
A.limit_threads(4)
folder, out = A.PAPER / "exploratory/A529_cell_lines/output/units", []
y = []
for f in sorted(folder.glob("*.parquet")):
    if f.stem in ("Lymphoid", "Myeloid"):
        continue
    u = pd.read_parquet(f)
    u = u.assign(stratum=f.stem + "|" + u.stratum.astype(str))
    u = u[u.groupby("stratum").donor.transform("size") >= 5].reset_index(drop=True)
    if f.stem == "Fibroblast":
        out += report("fibroblast lines", adjusted(u[A.GENES], u[references(u)], u.depth, u.stratum)[0])
    elif len(u) >= 20:
        y.append(adjusted(u[A.GENES], u[references(u)], u.depth, u.stratum)[0])
out += report("cancer lines", np.concatenate(y))
print(pd.DataFrame(out).round(2).to_string(), flush=True)
A.CANCERS = ("ESCA", "PAAD", "LUAD")
hold = {}
original, A.unit = A.unit, lambda name, group, X14, Xref, depth, strata, *_, **__: hold.update({f"{name} {group}": adjusted(X14, Xref, depth, strata)[0]}) or {}
list(A.tumours(0, None))
A.unit = original
for name, v in hold.items():
    out += report(name, v)
t = pd.DataFrame(out)
t.to_csv(A.OUT / "axis_without_bmal1.csv", index=False)
print(t.round(2).to_string())
