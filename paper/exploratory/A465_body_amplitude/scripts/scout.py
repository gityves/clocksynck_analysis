"""A465 design scout (2026-12-07, before registration; design only, NOT BLIND for A465's gate threshold).

Per cohort (60 + 60 donors, control 08-18 h, case window as listed, every compartment's amplitude x 1 or x 0.7 in the
case arm, gene noise 0.35, seeds 0-11): the pooled host, each arm's deconvolved host covariance (covariance of the
unshrunk anchor estimates minus their mean measurement covariance, as `_core.host.arm_posterior`), its anisotropy
(lambda1 - lambda2) / (lambda1 + lambda2), the arc span that a uniform arc of that anisotropy would have, and the
arc-corrected amplitude V / (1 - sinc^2(span / 2)).

    python scout.py out.csv [none|estimate]     (noise model of the Dataset: `extra_poisson`)
Outputs: output/scout/scout_none.csv, scout_estimate.csv
"""
import sys, warnings
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import brentq
ROOT = "/home/maxine/Documents/paychere/scCircadianOverview"
sys.path.insert(0, ROOT + "/paper/exploratory/compass_2026-12-03/audit")
from common import ANCHORS, WF, arms
from clocksync.config import limit_threads
from clocksync.dataset import Dataset
from clocksync._core import host as A

EP = sys.argv[2] if len(sys.argv) > 2 else "none"
BASE = {"fibroblast": (1.0, 0.0, 0.08), "endothelial cell": (0.9, 0.3, 0.08), "pericyte": (0.8, -0.3, 0.08),
        **{f"organ{i}": (0.6 + 0.4 * i / 6, -2 + 4 * i / 6, 0.1) for i in range(7)}}
sinc = lambda x: np.sinc(x / np.pi)
def rho_of(T):
    lt = (1 - sinc(T)) / 2; lr = (1 + sinc(T)) / 2 - sinc(T / 2) ** 2
    return (lt - lr) / (lt + lr)
def span(r):
    if r <= rho_of(2 * np.pi - 1e-6): return 2 * np.pi
    if r >= rho_of(1e-3): return 1e-3
    return brentq(lambda T: rho_of(T) - r, 1e-3, 2 * np.pi - 1e-6)

def arm_sigma(sigma, f, f_cov):
    Si = np.linalg.inv(sigma); K = np.eye(2)[None] - f_cov @ Si; Ki = np.linalg.inv(K)
    r = np.einsum("nab,nb->na", Ki, f); S = Ki @ sigma - sigma[None]
    return np.cov(r.T) - 0.5 * (S + np.swapaxes(S, 1, 2)).mean(0)

def one(w, amp, seed, tau):
    limit_threads(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ch = {"case": {k: dict(amp=amp) for k in BASE}}
        t, d = arms(BASE, ch, n=(60, 60), windows=((8, 18), w), seed=seed, tau=tau, with_genome=False)
        ds = Dataset(t, anchors=list(ANCHORS), donors=d, extra_poisson=EP)
        out = []
        h = A.host(ds.data, ds.anchors)
        lab = d.status.reindex(np.asarray(h.resections)).to_numpy()
        for g in ("control", "case"):
            m = lab == g
            ev = np.linalg.eigvalsh(arm_sigma(h.sigma_f, h.f[m], h.f_cov[m]))
            V = ev.sum(); r = (ev[1] - ev[0]) / V
            T = span(r)
            out.append(dict(arm=g, V=V, rho=r, span_h=T * 12 / np.pi, A2=V / (1 - sinc(T / 2) ** 2)))
    o = pd.DataFrame(out)
    return dict(window=f"{w[0]}-{w[1]}", amp=amp, seed=seed, tau=tau,
                logV=np.log(o.V[1] / o.V[0]), logA2=np.log(o.A2[1] / o.A2[0]),
                span0=o.span_h[0], span1=o.span_h[1], rho0=o.rho[0], rho1=o.rho[1])

if __name__ == "__main__":
    jobs = [(w, a, s, tau) for w in [(8, 18), (11, 15), (10, 16), (0, 24)] for a in (1.0, 0.7)
            for s in range(12) for tau in (0.35,)]
    r = pd.DataFrame(Parallel(n_jobs=8)(delayed(one)(*j) for j in jobs))
    r.to_csv(sys.argv[1], index=False)
    print(r.groupby(["window", "amp"])[["logV", "logA2", "span0", "span1", "rho0", "rho1"]].median().round(3))
    print(r.groupby(["window", "amp"])[["logV", "logA2"]].std().round(3))
