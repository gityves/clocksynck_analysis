"""A529 post hoc E (after the descriptive score and sensitivities; label E, no verdict): shape of the clock-gene state across cell lines.
Pooled solid lineages, log fraction of the 14 genes centred within lineage x library type. (1) eigenvalues of the 14-gene covariance and
the loading of PC1 / PC2 per gene; (2) the state projected on the waveform plane (cos, sin of the GTEx acrophases, amplitude weighted):
2x2 covariance eigenvalues, ellipticity iota = 1 - l2/l1... reported as l2/l1 and the axis angle; each beside 200 matched pseudo-waveform
sets (same phases and amplitudes carried by non-clock genes of matched mean and variance).  Output: output/posthoc_shape/."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE.parents[3] / "exploratory" / "A401_cancer_timekeeping" / "scripts")); sys.path.insert(0, str(HERE.parents[3]))
import numpy as np, pandas as pd
import a529 as M
import a441 as A
from clocksync.paired import pseudo_waveforms
OUT = M.OUT / "posthoc_shape"; OUT.mkdir(exist_ok=True)
W = A.BASE
amp, psi = np.asarray(W.amp, float), np.asarray(W.psi, float)
frames = {l: A.Unit(M.frame(l)) for l in M.lineages(M.SOLID)}

def centred(u, genes):
    y = np.log((u.counts(genes) + 0.5) / u.depth[:, None])
    for g in u.groups:
        pass
    return u.R @ y  # residual on stratum, intercept

def plane(Y, amp, psi):
    a = Y @ (amp * np.cos(psi)); b = Y @ (amp * np.sin(psi))
    X = np.column_stack([a, b]); return X

def stats(Ys, amp, psi):
    X = np.vstack([plane(Y, amp, psi) for Y in Ys])
    ev = np.linalg.eigvalsh(np.cov(X.T))[::-1]
    S = np.cov(X.T); ang = 0.5 * np.degrees(np.arctan2(2 * S[0, 1], S[0, 0] - S[1, 1]))
    return ev[1] / ev[0], ev[0] + ev[1], ang

real = [centred(u, W.genes) for u in frames.values()]
Yall = np.vstack(real)
Yall = Yall - Yall.mean(0)
ev, V = np.linalg.eigh(np.cov(Yall.T)); o = np.argsort(ev)[::-1]; ev, V = ev[o], V[:, o]
load = pd.DataFrame({"gene": W.genes, "phase_h": (np.degrees(psi) % 360) / 15, "amp": amp, "PC1": V[:, 0], "PC2": V[:, 1], "PC3": V[:, 2]})
load.to_csv(OUT / "loadings.csv", index=False)
pd.DataFrame({"pc": range(1, 15), "eigenvalue": ev, "share": ev / ev.sum()}).to_csv(OUT / "eigenvalues.csv", index=False)
r, tot, ang = stats(real, amp, psi)
rng = np.random.default_rng(5290)
ratios, tots = [], []
# companions: matched family, each set carries the real phases and amplitudes
pool = A.Unit(M.frame(M.lineages(M.SOLID)[0]))
rows = []
for kind in ("matched", "responsive"):
    ws = []
    for l, u in frames.items():
        ws.append(pseudo_waveforms(u.log_mean(), 200, np.random.default_rng([5290, M.SOLID.index(l), 1]), W, kind))
    for j in range(200):
        Ys = [centred(u, ws[k][j].genes) for k, u in enumerate(frames.values())]
        rc, tc, ac = stats(Ys, amp, psi)
        rows.append(dict(kind=kind, set=j, ratio=rc, total=tc))
C = pd.DataFrame(rows); C.to_csv(OUT / "companions.csv", index=False)
res = pd.DataFrame([dict(readout="clock 14 genes", ratio_l2_over_l1=r, plane_variance=tot, axis_deg=ang, n_lines=len(Yall))])
for kind, g in C.groupby("kind"):
    res[f"{kind}_ratio_q05_med_q95"] = "%.3f / %.3f / %.3f" % tuple(np.quantile(g.ratio, [.05, .5, .95]))
    res[f"{kind}_plane_var_med"] = float(g.total.median())
res.to_csv(OUT / "plane.csv", index=False)
print(load.round(3).to_string(index=False)); print((ev / ev.sum()).round(3)); print(res.T.to_string())
