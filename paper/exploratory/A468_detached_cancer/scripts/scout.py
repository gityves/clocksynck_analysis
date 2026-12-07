"""A468 design scout (simulated cohorts only; no real data). Own-clock statistics of a target's host-residual clock-gene
covariance (as `Study.own_rhythm`): in-plane total and minor eigenvalue against planes of uniform random acrophases
(`p_tot`, `p_minor`) and against permuted acrophases (`pp_tot`, `pp_minor`). Target states added to a clock-free
target: R, uniform phases at radius r; L, one axis with the same in-plane variance (A446); N, none. Cohort: three
stromal anchors (H464.7), 08-18 h, gene noise 0.35, clock x 2.5 (A466); the anchors' clock radius is 2.5.

    python scout.py --jobs 12      -> ../output/scout/{calls.csv, rates.csv}
"""
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import clocksync as cs
from clocksync._core import factor
from clocksync._core.plane import FLOOR, projector
from clocksync._core.study import _centre
from clocksync.config import limit_threads
from clocksync.dataset import Dataset
from clocksync.simulate import Compartment, simulate
from clocksync.waveform import HOURS, Waveform

OUT = Path(__file__).resolve().parents[1] / "output" / "scout"
WF = cs.gtex()
ANCHORS = ["fibroblast", "endothelial cell", "pericyte"]


def in_plane(st, k, hosts, n_perm, seed):
    host, i, y, w, f, C, Xc, q = st._against_host(k, hosts)
    n, G = y.shape
    _, summ = st.gene_loadings(k, n_perm=0, hosts=hosts)
    M = factor.conformal(summ.z_amplitude * np.exp(1j * summ.z_offset_h / HOURS))
    R = _centre(y - (f @ M.T) @ Xc.T, q)
    P = np.eye(G) - 1.0 / G
    pois = P @ np.diag(np.mean(1.0 / np.maximum(st.counts[i], FLOOR), 0)) @ P
    S = R.T @ R / max(n - q.max() - 1, 1) - pois - Xc @ M @ C.mean(0) @ M.T @ Xc.T
    wk = np.median(w, 0)
    ev = lambda wf: np.linalg.eigvalsh(projector(wf, wk) @ S @ projector(wf, wk).T)
    rng = np.random.default_rng(seed)
    o = ev(WF)
    nu = np.array([ev(Waveform(WF.genes, WF.amp, rng.uniform(0, 2 * np.pi, len(WF.genes)), WF.mesor, WF.sd, "u"))
                   for _ in range(n_perm)])
    npm = np.array([ev(WF.permuted(rng)) for _ in range(n_perm)])
    p = lambda a, b: (1 + np.sum(b >= a)) / (1 + len(b))
    return dict(lam_minor=o[0], lam_major=o[1], p_tot=p(o.sum(), nu.sum(1)), p_minor=p(o[0], nu[:, 0]),
                pp_tot=p(o.sum(), npm.sum(1)), pp_minor=p(o[0], npm[:, 0]))


def one(sc, r, n, depth, seed, n_perm=200):
    limit_threads(1)
    warnings.simplefilter("ignore")
    comps = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(.3j), 0.05),
             "pericyte": Compartment(0.8, 0.08), "target": Compartment(0.0, 0.0)}
    t, _ = simulate(WF, comps, n=n, window_h=(8, 18), seed=seed, depth=depth, tau=0.35, amplitude=2.5)
    rng = np.random.default_rng([seed, 11])
    m = (t.compartment == "target").to_numpy()
    phi, th = rng.uniform(0, 2 * np.pi, m.sum()), rng.uniform(0, 2 * np.pi)
    b = np.zeros((m.sum(), 2))
    if sc == "R":
        b = r * np.c_[np.cos(phi), np.sin(phi)]
    elif sc == "L":
        b = r * np.sqrt(2) * np.cos(phi)[:, None] * np.array([np.cos(th), np.sin(th)])[None, :]
    X = t.loc[m, list(WF.genes)].to_numpy(float)
    t.loc[m, list(WF.genes)] = rng.poisson(X * np.exp(b @ WF.X.T))
    ds = Dataset(t.rename(columns={"resection": "donor"}), anchors=ANCHORS, waveform=WF)
    return dict(scenario=sc, r=r, n=n, depth=depth, seed=seed, **in_plane(ds.joint(), "target", ANCHORS, n_perm, seed))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--reps", type=int, default=30)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [(sc, r, n, dp, s) for sc in "RLN" for r in ((0.5, 1.0, 1.5, 2.5) if sc != "N" else (0.0,))
            for n in (20, 40, 70) for dp in (2e5, 2e6) for s in range(a.reps)]
    d = pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(one)(*j) for j in jobs))
    d.to_csv(OUT / "calls.csv", index=False)
    for u in ("", "p"):
        d[f"{u}both"] = (d[f"p{u}_tot"] < .05) & (d[f"p{u}_minor"] < .05)
    r = d.groupby(["scenario", "r", "n", "depth"])[["both", "pboth"]].mean().reset_index()
    r = r.rename(columns={"both": "call_uniform", "pboth": "call_permuted"})
    r.to_csv(OUT / "rates.csv", index=False)
    print(r.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
