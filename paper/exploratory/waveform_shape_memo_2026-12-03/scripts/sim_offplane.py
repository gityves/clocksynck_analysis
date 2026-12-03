"""Untimed waveform-shape diagnostics at a hospital-hours design (synthetic only): power and type I of
(a) the off-plane test: do the target's clock-gene residuals outside the waveform plane load on the host's arc?
    (Hotelling T^2 of the regression of the 11 off-plane coordinates on the host's major-axis coordinate);
(b) the in-plane general-map test (A460): F-test of b = 0 in beta = mu + a h + b conj(h).
Target loadings = a GTEx tissue's waveform (shipped aggregates), scaled so that its conformal projection is 1; host =
mean of three anchors with the global waveform. Also reported: the conformal offset bias the shape causes (h), and the
calibrated bound 1.7 x off_hat x |rho_hat| on it.

    sim_offplane.py n_rep outdir
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats

import clocksync as cs
from clocksync._core.plane import projector
from clocksync.waveform import GTEX_NPZ

W = 2 * np.pi / 24
HOURS = 1 / W
n_rep, outdir = int(sys.argv[1]), sys.argv[2]
g = cs.gtex()
G = len(g.genes)
L = projector(g)
D = np.column_stack([np.ones(G), g.X])
Q = np.linalg.svd(np.eye(G) - D @ np.linalg.pinv(D))[0][:, :G - 3]  # orthonormal basis of the off-plane space
npz = np.load(GTEX_NPZ, allow_pickle=False)
idx = {v["key"]: i for i, v in json.loads(str(npz["index"])).items()}


def loadings(tissue):
    if tissue == "global":
        return g.X.copy()
    i = idx[tissue]
    A, P = npz[f"{i}_amp"], npz[f"{i}_psi"]
    U = np.column_stack([A * np.cos(P), A * np.sin(P)])
    M = L @ U
    z = complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / 2
    c = np.array([[z.real, -z.imag], [z.imag, z.real]])
    return U @ np.linalg.inv(c)  # conformal projection of the target = 1: pure shape


def zw(M):
    return complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / 2, complex(M[0, 0] - M[1, 1], M[1, 0] + M[0, 1]) / 2


def one(U_t, n, tau, psi_t, rng, lam=1.9):
    t = rng.uniform(8, 18, n) + rng.normal(0, 1, n)
    F = lam * np.exp(rng.normal(0, 0.15, n)) * np.exp(1j * W * t)
    Fr = np.column_stack([F.real, F.imag])
    host = np.zeros((n, 2))
    for _ in range(3):  # anchors: global shape, coupling about 0.7
        y = Fr @ g.X.T + rng.normal(0, 0.3, (n, G)) + (rng.normal(0, np.sqrt(0.25), (n, 2)) @ g.X.T)
        host += y @ L.T / 3
    y_t = Fr @ U_t.T + rng.normal(0, tau, (n, G)) + rng.normal(0, np.sqrt(psi_t), (n, 2)) @ g.X.T
    y_t -= y_t.mean(1, keepdims=True)
    h = host - host.mean(0)
    # (a) off-plane: regress the 11 off-plane coordinates on the host's major-axis coordinate
    evals, evecs = np.linalg.eigh(np.cov(h.T))
    a = h @ evecs[:, -1]
    Z = y_t @ Q
    Z -= Z.mean(0)
    B = a @ Z / (a @ a)
    E = Z - np.outer(a, B)
    S = E.T @ E / (n - 2)
    T2 = (a @ a) * B @ np.linalg.solve(S, B)
    p_off = G - 3
    Fo = (n - 1 - p_off) / (p_off * (n - 2)) * T2
    p_a = stats.f.sf(Fo, p_off, n - 1 - p_off)
    off_hat = np.sqrt(max(B @ B - np.trace(S) / (a @ a), 0)) / np.linalg.norm(y_t.T @ a / (a @ a))  # noise-corrected
    # (b) in-plane general map: F-test of b = 0
    beta = y_t @ L.T
    beta -= beta.mean(0)
    hc = h[:, 0] + 1j * h[:, 1]
    Xg = np.column_stack([np.ones(n), h[:, 0], h[:, 1]])
    Bg = np.linalg.lstsq(Xg, beta, rcond=None)[0]
    rss_u = np.sum((beta - Xg @ Bg) ** 2)
    Dc = np.block([[np.ones((n, 1)), np.zeros((n, 1)), h[:, :1], -h[:, 1:]], [np.zeros((n, 1)), np.ones((n, 1)), h[:, 1:], h[:, :1]]])
    yv = np.r_[beta[:, 0], beta[:, 1]]
    cf = np.linalg.lstsq(Dc, yv, rcond=None)[0]
    rss_c = np.sum((yv - Dc @ cf) ** 2)
    Fi = ((rss_c - rss_u) / 2) / (rss_u / (2 * n - 6))
    p_b = stats.f.sf(Fi, 2, 2 * n - 6)
    zc = complex(cf[2], cf[3])  # conformal loading on the host
    rho_hat = np.conj(np.mean(hc ** 2)) / np.mean(np.abs(hc) ** 2)
    return p_a, p_b, np.angle(zc) * HOURS, off_hat, abs(rho_hat)


tissues = ["global", "Liver", "Lung", "Skin - Sun Exposed (Lower leg)", "Colon - Transverse", "Muscle - Skeletal",
           "Adrenal Gland", "Brain - Frontal Cortex (BA9)", "Brain - Hippocampus", "Testis"]
rows = []
rng = np.random.default_rng(4601)
for tissue in tissues:
    U = loadings(tissue)
    M = L @ U
    z, w = zw(M)
    R = (np.eye(G) - D @ np.linalg.pinv(D)) @ U
    tt = np.array([-np.sin(13 * W), np.cos(13 * W)])
    off_true = np.linalg.norm(R @ tt) / np.linalg.norm(U @ tt)
    for n in (20, 40, 80):
        for c_label, tau, psi_t in (("c0.6 gene-noise", 0.47, 0.0), ("c0.3 gene-noise", 0.88, 0.0), ("c0.6 half in-plane", 0.33, 0.27)):
            res = np.array([one(U, n, tau, psi_t, rng) for _ in range(n_rep)])
            # offset of the global-shape target under the same design is the reference (host frame), so report
            # the conformal offset relative to that of an identical global target, computed once per cell below
            rows.append(dict(tissue=tissue, e=abs(w / z), off_true=off_true, n=n, noise=c_label,
                             power_off=np.mean(res[:, 0] < 0.05), power_in=np.mean(res[:, 1] < 0.05),
                             offset_h=np.angle(np.mean(np.exp(1j * res[:, 2] * W))) * HOURS,
                             off_hat=np.median(res[:, 3]), rho_hat=np.median(res[:, 4])))
        print(tissue, "done", flush=True)
T = pd.DataFrame(rows)
ref = T[T.tissue == "global"].set_index(["n", "noise"]).offset_h
T["offset_bias_h"] = [((r.offset_h - ref.loc[(r.n, r.noise)]) + 12) % 24 - 12 for r in T.itertuples()]
T.to_csv(f"{outdir}/sim_offplane.csv", index=False)
pd.set_option("display.width", 220)
print(T.drop(columns="offset_h").round(3).to_string(index=False))
