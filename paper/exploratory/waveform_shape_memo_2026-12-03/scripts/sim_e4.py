"""Shape tests on the same synthetic hospital-hours data (08-18 h): clocksync's existing E4 likelihood-ratio flag
(`Dataset.gene_loadings`, permutation null), the off-plane test (11 off-plane coordinates on the host's major axis,
Hotelling T^2) and the in-plane general-map F-test (A460). Counts at bulk depth; three global-shape anchors define the
host (anchor coupling `c_anchor`); the target carries a GTEx tissue's waveform scaled to a conformal projection of 1.

    sim_e4.py n_rep n_perm outdir [tissue ...]   (default: all eight tissues; one output file per call)
"""
import json
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats

import clocksync as cs
from clocksync._core.plane import projector
from clocksync.config import limit_threads
from clocksync.waveform import GTEX_NPZ

limit_threads(4)
W = 2 * np.pi / 24
n_rep, n_perm, outdir = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
g = cs.gtex()
G = len(g.genes)
L = projector(g)
D = np.column_stack([np.ones(G), g.X])
Q = np.linalg.svd(np.eye(G) - D @ np.linalg.pinv(D))[0][:, :G - 3]
npz = np.load(GTEX_NPZ, allow_pickle=False)
idx = {v["key"]: i for i, v in json.loads(str(npz["index"])).items()}
mesor = np.asarray(g.mesor, float)


def loadings(tissue):
    if tissue == "global":
        return g.X.copy()
    i = idx[tissue]
    A, P = npz[f"{i}_amp"], npz[f"{i}_psi"]
    U = np.column_stack([A * np.cos(P), A * np.sin(P)])
    M = L @ U
    z = complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / 2
    return U @ np.linalg.inv(np.array([[z.real, -z.imag], [z.imag, z.real]]))


def dataset(U_t, n, tau_t, psi_t, psi_a, rng, lam=1.9, depth=3e7):
    t = rng.uniform(8, 18, n) + rng.normal(0, 1, n)
    F = lam * np.exp(rng.normal(0, 0.15, n)) * np.exp(1j * W * t)
    Fr = np.column_stack([F.real, F.imag])
    rows = []
    for name, U, tau, psi in (("a1", g.X, 0.3, psi_a), ("a2", g.X, 0.3, psi_a), ("a3", g.X, 0.3, psi_a), ("target", U_t, tau_t, psi_t)):
        off = rng.normal(0, 0.3, G)
        y = mesor + off + Fr @ U.T + rng.normal(0, tau, (n, G)) + rng.normal(0, np.sqrt(psi), (n, 2)) @ g.X.T
        for s in range(n):
            rows.append([f"d{s:03d}", name, depth, *rng.poisson(depth * np.exp(y[s]))])
    return pd.DataFrame(rows, columns=["donor", "compartment", "depth", *g.genes])


def tests(tab, rng):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = cs.Dataset(tab, anchors=["a1", "a2", "a3"])
        _, summ = ds.gene_loadings("target", n_perm=n_perm, seed=int(rng.integers(1 << 31)), hosts=["a1", "a2", "a3"])
        host = ds.host()
    tg = tab[tab.compartment == "target"].set_index("donor").loc[host.index]
    y = np.log(np.maximum(tg[list(g.genes)].to_numpy(float), 0.5) / tg.depth.to_numpy(float)[:, None])
    y -= y.mean(1, keepdims=True)
    h = np.array(host[["x", "y"]].to_numpy(float))
    h -= h.mean(0)
    n = len(h)
    a = h @ np.linalg.eigh(np.cov(h.T))[1][:, -1]
    Z = y @ Q
    Z -= Z.mean(0)
    B = a @ Z / (a @ a)
    E = Z - np.outer(a, B)
    T2 = (a @ a) * B @ np.linalg.solve(E.T @ E / (n - 2), B)
    p_off = stats.f.sf((n - 1 - (G - 3)) / ((G - 3) * (n - 2)) * T2, G - 3, n - 1 - (G - 3))
    beta = y @ L.T
    beta -= beta.mean(0)
    Xg = np.column_stack([np.ones(n), h])
    rss_u = np.sum((beta - Xg @ np.linalg.lstsq(Xg, beta, rcond=None)[0]) ** 2)
    Dc = np.block([[np.ones((n, 1)), np.zeros((n, 1)), h[:, :1], -h[:, 1:]], [np.zeros((n, 1)), np.ones((n, 1)), h[:, 1:], h[:, :1]]])
    yv = np.r_[beta[:, 0], beta[:, 1]]
    rss_c = np.sum((yv - Dc @ np.linalg.lstsq(Dc, yv, rcond=None)[0]) ** 2)
    p_in = stats.f.sf(((rss_c - rss_u) / 2) / (rss_u / (2 * n - 6)), 2, 2 * n - 6)
    return summ.p, p_off, p_in


tissues = sys.argv[4:] or ["global", "Liver", "Lung", "Skin - Sun Exposed (Lower leg)", "Muscle - Skeletal",
                          "Adrenal Gland", "Brain - Frontal Cortex (BA9)", "Testis"]
# (label, target gene noise, target in-plane noise, anchor in-plane noise): anchors at coupling ~0.8 or ~0.5
cells = [("target c0.6, anchors c0.8", 0.33, 0.27, 0.1), ("target c0.6, anchors c0.5", 0.33, 0.27, 0.6),
         ("target c0.3, anchors c0.8", 0.88, 0.0, 0.1)]
rng = np.random.default_rng([4602, sum(map(ord, "".join(tissues)))])
rows = []
for tissue in tissues:
    U = loadings(tissue)
    for n in (40, 80):
        for label, tau_t, psi_t, psi_a in cells:
            P = np.array([tests(dataset(U, n, tau_t, psi_t, psi_a, rng), rng) for _ in range(n_rep)])
            rows.append(dict(tissue=tissue, n=n, design=label, E4=np.mean(P[:, 0] < 0.05), off_plane=np.mean(P[:, 1] < 0.05),
                             in_plane=np.mean(P[:, 2] < 0.05)))
            print(rows[-1], flush=True)
T = pd.DataFrame(rows)
tag = "_".join(t.split(" ")[0].lower() for t in tissues)
T.to_csv(f"{outdir}/sim_e4_{tag}.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(3).to_string(index=False))
