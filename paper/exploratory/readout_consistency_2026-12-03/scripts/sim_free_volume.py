"""Synthetic check (no data read): template-free volume against clocksync's template volume.

Template-free volume of a compartment: the noise-corrected variance of all its clock genes explained by the host (each
gene regressed on the host posterior means; minus 2 x the summed residual variances), a square root taken; it uses no
template amplitude or acrophase. Compared with clocksync's z2 on the same replicates: bias against the global-shape
target of equal template-free volume (ratio of medians) and noise (robust CV over replicates). Design of
`sim_capture.py`.

    sim_free_volume.py n_rep outdir
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
N_REP, OUTDIR = int(sys.argv[1]), sys.argv[2]
exec(open(HERE / "sim_capture.py").read().split("shapes = [")[0])  # shape(), table(), q_true() and the template
n_rep, outdir = N_REP, OUTDIR


def free_volume(ds):
    st = ds.joint()
    host, i, y, w, f, _, Xc, q = st._against_host("target", ["a1", "a2", "a3"])
    yc = y - y.mean(0)
    fc = f - f.mean(0)
    B = np.linalg.solve(fc.T @ fc, fc.T @ yc)
    E = yc - fc @ B
    df = len(yc) - 3
    ss = np.trace(B.T @ (fc.T @ fc) @ B) - 2 * np.trace(E.T @ E) / df
    return max(ss, 0.0) / len(yc)


shapes = ["global", "Liver", "Lung", "Skin - Sun Exposed (Lower leg)", "Muscle - Skeletal", "Adrenal Gland",
          "Brain - Frontal Cortex (BA9)", "Testis", "amp0.3", "amp0.6", "phase1", "phase2"]
rows = []
for dname, n, window in [("window n80", 80, True), ("window n40", 40, True), ("full n80", 80, False)]:
    for sname in shapes:
        rng = np.random.default_rng([4636, len(rows)])
        for r in range(n_rep):
            tab = table(shape(sname, rng), n, window, 0.33, 0.27, rng)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ds = cs.Dataset(tab, anchors=["a1", "a2", "a3"])
                z2 = ds.fit(n_boot=0, gate=False, targets=["target"]).table.loc["target", "z2"]
                v = free_volume(ds)
            rows.append(dict(design=dname, shape=sname, rep=r, z2=z2, free=v))
        print(dname, sname, flush=True)
R = pd.DataFrame(rows)
R.to_csv(f"{outdir}/sim_free_volume_reps.csv", index=False)
rcv = lambda x: (np.quantile(x, 0.75) - np.quantile(x, 0.25)) / 1.349 / np.median(x)
A = R.groupby(["design", "shape"]).agg(z2=("z2", "median"), free=("free", "median"), cv_z2=("z2", rcv), cv_free=("free", rcv)).reset_index()
for c in ("z2", "free"):
    A[f"{c}_ratio"] = [r[c] / A[(A.design == r.design) & (A["shape"] == "global")][c].iloc[0] for _, r in A.iterrows()]
A.to_csv(f"{outdir}/sim_free_volume.csv", index=False)
pd.set_option("display.width", 200)
print(A.round(3).to_string(index=False))
