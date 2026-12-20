"""Spliced only (not blind, A441 scored these): clock-plane variance of the real spliced state against gene-permuted copies."""
import sys, warnings
sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A533_tumour_lead/scripts")
import numpy as np, pandas as pd
import a533_power as A
from clocksync import lead as L
from clocksync.paired import projector
warnings.filterwarnings("ignore")
units = A.load_units()
rng = np.random.default_rng(5330)
for name, U in units.items():
    for comp in ("cancer", "stroma"):
        R = U[comp]
        Lp = projector(pd.DataFrame(R.s, columns=A.GENES), A.WF)
        z = L.plane_states(R.s, R.ds, Lp, R.Z)
        v = np.mean(np.abs(z) ** 2)
        vp = []
        for _ in range(200):
            ps, _u = A.permuted_counts(R, rng)
            vp.append(np.mean(np.abs(L.plane_states(ps, R.ds, Lp, R.Z)) ** 2))
        vp = np.median(vp)
        print(f"{name:7s} {comp:7s} n={len(z):3d} plane var real {v:.4f} permuted median {vp:.4f} excess share {(v - vp) / v:.2f}")
