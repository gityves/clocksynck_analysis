"""Geometry of the shipped GTEx tissue waveforms against the global one (aggregate parameters only; no data read).

Per tissue entry: in-plane ellipticity e = |w|/|z| of its loadings under the global projector, the off-plane fraction of
its loadings (all, and along the arc tangent of an 08-18 h window, 13 h), the ridge leave-one-tissue-out prediction of w
from the tangent off-plane loading, and the ellipticity of brain regions under the 'Brain' group template.

    profiles.py   -> output/{profile_geometry,predict_w_loo,brain_template}.csv
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync._core.plane import projector
from clocksync.waveform import GTEX_NPZ

W = 2 * np.pi / 24
OUT = Path(__file__).resolve().parents[1] / "output"
GROUPS = {"Adipose Tissue", "Blood", "Blood Vessel", "Brain", "Breast", "Colon", "Esophagus", "Heart", "Kidney", "Muscle",
          "Nerve", "Salivary Gland", "Skin", "global"}  # organ groups duplicating their members
g = cs.gtex()
G = len(g.genes)
L = projector(g)
D = np.column_stack([np.ones(G), g.X])
H = D @ np.linalg.pinv(D)
Q = np.linalg.svd(np.eye(G) - H)[0][:, :G - 3]
npz = np.load(GTEX_NPZ, allow_pickle=False)
idx = {v["key"]: i for i, v in json.loads(str(npz["index"])).items()}


def U(key, psi_global=False):
    i = idx[key]
    A, P = npz[f"{i}_amp"], g.psi if psi_global else npz[f"{i}_psi"]
    return np.column_stack([A * np.cos(P), A * np.sin(P)])


def zw(M):
    return complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / 2, complex(M[0, 0] - M[1, 1], M[1, 0] + M[0, 1]) / 2


def shape(key):
    """Loadings rescaled so that their conformal projection is 1 (pure shape), and w."""
    u = U(key)
    z, _ = zw(L @ u)
    u = u @ np.linalg.inv(np.array([[z.real, -z.imag], [z.imag, z.real]]))
    return u, zw(L @ u)[1]


tan = lambda h: np.array([-np.sin(h * W), np.cos(h * W)])
rows = []
for key in sorted(k for k in idx if k != "global"):
    for kind in ("full", "amp"):
        u = U(key, psi_global=kind == "amp")
        z, w = zw(L @ u)
        R = (np.eye(G) - H) @ u
        rows.append(dict(tissue=key, profile=kind, group_entry=key in GROUPS, e=abs(w / z),
                         off=np.linalg.norm(R) / np.linalg.norm(u),
                         off_t13=np.linalg.norm(R @ tan(13)) / np.linalg.norm(u @ tan(13)),
                         sd_log_amp=float(np.std(np.log(npz[f"{idx[key]}_amp"] / g.amp)))))
P = pd.DataFrame(rows)
P.to_csv(OUT / "profile_geometry.csv", index=False)

keys = [k for k in idx if k not in GROUPS]
excl = lambda k: k.startswith("Brain") or k in ("Testis", "Whole Blood")
rows = []
for t_h in (13, 7, 1):
    X, Y = [], []
    for k in keys:
        u, w = shape(k)
        X.append(Q.T @ (u @ tan(t_h)))
        Y.append([w.real, w.imag])
    X, Y = np.array(X), np.array(Y)
    for lam in (0.003, 0.01, 0.03, 0.1):
        pred = np.zeros_like(Y)
        for j in range(len(keys)):
            m = np.arange(len(keys)) != j
            pred[j] = X[j] @ np.linalg.solve(X[m].T @ X[m] + lam * np.eye(X.shape[1]), X[m].T @ Y[m])
        res = Y - pred
        per = np.array([not excl(k) for k in keys])
        rows.append(dict(tangent_h=t_h, ridge=lam, n_tissues=len(keys), loo_r2=1 - np.sum(res ** 2) / np.sum(Y ** 2),
                         w_med_peripheral=np.median(np.hypot(*Y[per].T)), err_med_peripheral=np.median(np.hypot(*res[per].T)),
                         w_med_brain_testis_blood=np.median(np.hypot(*Y[~per].T)),
                         err_med_brain_testis_blood=np.median(np.hypot(*res[~per].T))))
pd.DataFrame(rows).to_csv(OUT / "predict_w_loo.csv", index=False)

Lb = projector(cs.gtex("Brain"))
rows = []
for key in sorted(k for k in idx if k != "global" and k not in GROUPS):
    zb, wb = zw(Lb @ U(key))
    zg, wg = zw(L @ U(key))
    rows.append(dict(tissue=key, brain_region=key.startswith("Brain - "), e_global=abs(wg / zg),
                     arg_global_h=np.angle(wg / zg) / W, e_brain_template=abs(wb / zb)))
pd.DataFrame(rows).to_csv(OUT / "brain_template.csv", index=False)
print(P[P.profile == "full"].drop(columns="profile").round(3).to_string(index=False))
