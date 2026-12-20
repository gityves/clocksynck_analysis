"""A533 diagnosis, post hoc E (spliced only; not blind, A441 scored these counts): clock-plane variance of the real spliced state
against 200 gene-permuted copies (within stratum), per unit and compartment. Output ../output/diagnostics/spliced_share.csv."""
import sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
import a533_power as A
from clocksync import lead as L
from clocksync.paired import projector
warnings.filterwarnings("ignore")
units = A.load_units()
rng = np.random.default_rng(5330)
rows = []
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
        rows.append(dict(unit=name, compartment=comp, n=len(z), plane_var_real=v, plane_var_permuted_median=vp, excess_share=(v - vp) / v))
        print(f"{name:7s} {comp:7s} n={len(z):3d} plane var real {v:.4f} permuted median {vp:.4f} excess share {(v - vp) / v:.2f}")
out = Path(__file__).resolve().parents[1] / "output" / "diagnostics"
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows).to_csv(out / "spliced_share.csv", index=False)
