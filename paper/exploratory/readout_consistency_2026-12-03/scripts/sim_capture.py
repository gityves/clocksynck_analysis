"""Synthetic check (no data read): how a wrong template moves the compass readings of a compartment, and whether the
untimed capture share q = 1 - off_fraction^2 (`gene_loadings(block="off_plane")`) predicts it.

Cell-type-like design: three anchors with the global waveform (coupling ~0.8) and a target whose 14-gene loadings are a
GTEx tissue profile, or the global waveform with random log-amplitude or acrophase noise. Every target has the same
template-free volume (gene-level RMS loading equal to the global waveform's). Readings (`Dataset.fit`, target on the
anchor host): z2, own noise psi, coupling, offset; against the global-shape target of the same design (ratio /
difference). Truth q: in-plane share of the target's loading along the sampled arc's tangent (window, 13 h) or over
both axes (whole day).

    sim_capture.py n_rep outdir
"""
import json
import sys
import warnings

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync._core.plane import projector
from clocksync.config import limit_threads
from clocksync.waveform import GTEX_NPZ

limit_threads(4)
W = 2 * np.pi / 24
n_rep, outdir = int(sys.argv[1]), sys.argv[2]
g = cs.gtex()
G = len(g.genes)
L = projector(g)
D = np.column_stack([np.ones(G), g.X])
Hm = D @ np.linalg.pinv(D)
npz = np.load(GTEX_NPZ, allow_pickle=False)
idx = {v["key"]: i for i, v in json.loads(str(npz["index"])).items()}
mesor = np.asarray(g.mesor, float)


def shape(name, rng):
    if name == "global":
        U = g.X.copy()
    elif name.startswith("amp"):
        U = g.X * np.exp(rng.normal(0, float(name[3:]), G))[:, None]
    elif name.startswith("phase"):
        P = g.psi + rng.normal(0, float(name[5:]) * W, G)
        U = np.column_stack([g.amp * np.cos(P), g.amp * np.sin(P)])
    else:
        i = idx[name]
        A, P = npz[f"{i}_amp"], npz[f"{i}_psi"]
        U = np.column_stack([A * np.cos(P), A * np.sin(P)])
        M = L @ U
        z = complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / 2
        U = U @ np.linalg.inv(np.array([[z.real, -z.imag], [z.imag, z.real]]))  # offset 0 relative to the template
    return U * np.sqrt(np.sum(g.X ** 2) / np.sum(U ** 2))  # same template-free volume as the global waveform


def q_true(U, design):
    R = (np.eye(G) - Hm) @ U
    if design.startswith("window"):
        t = np.array([-np.sin(13 * W), np.cos(13 * W)])
        return 1 - np.sum((R @ t) ** 2) / np.sum((U @ t) ** 2)
    return 1 - np.sum(R ** 2) / np.sum(U ** 2)


def table(U_t, n, window, tau_t, psi_t, rng):
    t = (rng.uniform(8, 18, n) + rng.normal(0, 1, n)) if window else rng.uniform(0, 24, n)
    F = 1.9 * np.exp(rng.normal(0, 0.15, n)) * np.exp(1j * W * t)
    Fr = np.column_stack([F.real, F.imag])
    rows = []
    for name, U, tau, psi in (("a1", g.X, 0.3, 0.1), ("a2", g.X, 0.3, 0.1), ("a3", g.X, 0.3, 0.1), ("target", U_t, tau_t, psi_t)):
        y = mesor + rng.normal(0, 0.3, G) + Fr @ U.T + rng.normal(0, tau, (n, G)) + rng.normal(0, np.sqrt(psi), (n, 2)) @ g.X.T
        rows += [[f"d{s:03d}", name, 3e7, *rng.poisson(3e7 * np.exp(y[s]))] for s in range(n)]
    return pd.DataFrame(rows, columns=["donor", "compartment", "depth", *g.genes])


shapes = ["global", "Liver", "Lung", "Skin - Sun Exposed (Lower leg)", "Muscle - Skeletal", "Adrenal Gland",
          "Brain - Frontal Cortex (BA9)", "Testis", "amp0.3", "amp0.6", "phase1", "phase2"]
designs = [("window n80", 80, True), ("window n40", 40, True), ("full n80", 80, False)]
noises = [("c0.6", 0.33, 0.27), ("c0.3", 0.88, 0.0)]
rows = []
for dname, n, window in designs:
    for cname, tau, psi in noises:
        for sname in shapes:
            rng = np.random.default_rng([4635, len(rows)])
            for r in range(n_rep):
                U = shape(sname, rng)
                tab = table(U, n, window, tau, psi, rng)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    ds = cs.Dataset(tab, anchors=["a1", "a2", "a3"])
                    f = ds.fit(n_boot=0, gate=False, targets=["target"]).table.loc["target"]
                    off = ds.gene_loadings("target", hosts=["a1", "a2", "a3"], block="off_plane")[1]
                rows.append(dict(design=dname, noise=cname, shape=sname, rep=r, q_true=q_true(U, dname), z2=f.z2, psi=f.psi,
                                 coupling=f.coupling, offset_h=f.offset_h, off_fraction=off.off_fraction, p_off=off.p))
            print(dname, cname, sname, flush=True)
R = pd.DataFrame(rows)
R.to_csv(f"{outdir}/sim_capture_reps.csv", index=False)
ctrl = R[R["shape"] == "global"].groupby(["design", "noise"])[["z2", "psi", "coupling"]].median()
agg = R.groupby(["design", "noise", "shape"]).agg(q_true=("q_true", "median"), q_hat=("off_fraction", lambda x: np.median(1 - x ** 2)),
                                                    z2=("z2", "median"), psi=("psi", "median"), coupling=("coupling", "median"),
                                                    flag_rate=("p_off", lambda p: np.mean(p < 0.05))).reset_index()
agg["z2_ratio"] = [r.z2 / ctrl.loc[(r.design, r.noise), "z2"] for r in agg.itertuples()]
agg["psi_ratio"] = [r.psi / ctrl.loc[(r.design, r.noise), "psi"] for r in agg.itertuples()]
agg["coupling_diff"] = [r.coupling - ctrl.loc[(r.design, r.noise), "coupling"] for r in agg.itertuples()]
agg.to_csv(f"{outdir}/sim_capture.csv", index=False)
pd.set_option("display.width", 220)
print(agg.round(3).to_string(index=False))
