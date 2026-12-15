"""A500: within-compartment clock test (stage 1), signed coherence C against a marginal likelihood ratio, in simulation.

LR: log fractions centred per gene, projected off the all-ones direction (removes each sample's common offset),
    null u ~ N(0, A), A = Q' diag(v) Q; alternative u ~ N(0, A + tau^2 W_Q W_Q') (clock state s ~ N(0, tau^2 I):
    uniform phase, Rayleigh amplitude, marginalised in closed form). LR is maximised over tau^2 on a grid.
    Nulls: per-gene permutation (p_gene) and acrophase-permuted waveform on the same data (p_shape).
C:  `clocksync.stages.coherence_test` (per-gene permutations).

  run      every cell (scenario x n) x replicates   -> output/replicates.csv
  summary  rates and H500.1-3                        -> output/rates.csv, output/tests.csv
"""
from __future__ import annotations

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy.stats import binomtest

from clocksync import simulate as sim
from clocksync import stages as G
from clocksync.config import limit_threads
from clocksync.waveform import Waveform, gtex

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER))
from common.cli import parser  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "output"
ALPHA = 0.05
TAU2 = np.concatenate([[0.0], np.logspace(-5, 3, 400)])
NS = (10, 20, 40, 70)
TAU_GENE, DEPTH = 0.35, 3e6
RESPONSIVE = ("PER1", "PER2", "NR1D1")
SCENARIOS = {  # name: (amplitude, window, shift_sd, axis_sd, pulse)
    "N1": (0.0, None, 0.0, 0.0, 0.0),
    "N2a": (0.0, None, 0.2, 0.0, 0.0),
    "N2b": (0.0, None, 0.5, 0.0, 0.0),
    "N3": (0.0, None, 0.0, 0.3, 0.0),
    "N4": (0.0, None, 0.0, 0.0, 0.4),
    "A1_0.5": (0.5, None, 0.0, 0.0, 0.0),
    "A1_1.0": (1.0, None, 0.0, 0.0, 0.0),
    "A1_1.5": (1.5, None, 0.0, 0.0, 0.0),
    "A2_0.5": (0.5, (8.0, 18.0), 0.0, 0.0, 0.0),
    "A2_1.0": (1.0, (8.0, 18.0), 0.0, 0.0, 0.0),
    "A2_1.5": (1.5, (8.0, 18.0), 0.0, 0.0, 0.0),
    "A3": (1.0, (8.0, 18.0), 0.2, 0.0, 0.0),
}


# ---- likelihood ratio ----------------------------------------------------------------------------------------
def log_fractions(t: pd.DataFrame, genes) -> tuple[np.ndarray, np.ndarray]:
    """Log fractions centred per gene within strata, and the stratum code per row."""
    x = np.log(np.maximum(t[list(genes)].to_numpy(float), 0.5) / t.depth.to_numpy(float)[:, None])
    q = pd.factorize(t["stratum"])[0] if "stratum" in t else np.zeros(len(t), int)
    for s in np.unique(q):
        x[q == s] -= x[q == s].mean(0)
    return x, q


def _plane_terms(W: np.ndarray, Q: np.ndarray, Linv: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Eigenvalues lambda_j and unit eigenvectors U_j (columns) of M M', M = L^-1 Q' W."""
    M = Linv @ (Q.T @ W)
    lam, R = np.linalg.eigh(M.T @ M)
    lam = np.maximum(lam, 1e-12)
    return lam, (M @ R) / np.sqrt(lam)


def lr_stat(St: np.ndarray, lam: np.ndarray, U: np.ndarray, dof: int) -> float:
    """max over tau^2 of 2 (l1 - l0) for whitened covariance St."""
    c = np.einsum("gj,gh,hj->j", U, St, U)
    tl = TAU2[:, None] * lam[None, :]
    f = np.sum(tl * c / (1.0 + tl) - np.log1p(tl), axis=1)
    return float(dof * f.max())


def lr_test(x: np.ndarray, q: np.ndarray, wf: Waveform, n_perm: int, rng: np.random.Generator) -> dict:
    """LR with its per-gene permutation null (p_gene) and acrophase-permutation null (p_shape)."""
    n, g = x.shape
    dof = n - len(np.unique(q))
    Q = null_space(np.ones((1, g)))
    v = (x ** 2).sum(0) / dof
    Linv = np.linalg.inv(np.linalg.cholesky(Q.T @ np.diag(v) @ Q))

    def whitened(y):
        u = y @ Q
        return Linv @ (u.T @ u / dof) @ Linv.T

    St = whitened(x)
    lam, U = _plane_terms(wf.X, Q, Linv)
    obs = lr_stat(St, lam, U, dof)
    groups = [np.flatnonzero(q == s) for s in np.unique(q)]
    null_g = np.empty(n_perm)
    for r in range(n_perm):
        z = x.copy()
        for i in groups:
            for j in range(g):
                z[i, j] = x[rng.permutation(i), j]
        null_g[r] = lr_stat(whitened(z), lam, U, dof)
    null_s = np.array([lr_stat(St, *_plane_terms(wf.permuted(rng).X, Q, Linv), dof) for _ in range(n_perm)])
    p = lambda nl: float((1 + np.sum(nl >= obs)) / (1 + n_perm))
    return dict(lr=obs, p_gene=p(null_g), p_shape=p(null_s))


# ---- simulation ----------------------------------------------------------------------------------------------
def draw(wf: Waveform, scen: str, n: int, rng: np.random.Generator) -> pd.DataFrame:
    amp, window, shift_sd, axis_sd, pulse = SCENARIOS[scen]
    load = np.zeros(len(wf.genes))
    if axis_sd:
        load += rng.normal(0.0, axis_sd, len(wf.genes))
    if pulse:
        load += np.array([pulse if g in RESPONSIVE else 0.0 for g in wf.genes])
    t, _ = sim.simulate(wf, {"k": sim.Compartment()}, n=n, window_h=window or (0.0, 24.0),
                        jitter_h=1.0 if window else 0.0, amplitude=amp, depth=DEPTH, tau=TAU_GENE, shift_sd=shift_sd,
                        shared_load=load if load.any() else None, seed=int(rng.integers(2 ** 31)))
    f = np.minimum(np.exp(rng.normal(-0.6, 0.5, len(t))), 1.0)  # per-donor depth by binomial thinning
    genes = list(wf.genes)
    t[genes] = rng.binomial(t[genes].to_numpy(np.int64), f[:, None])
    t["depth"] = t.depth * f
    return t


def one(task) -> dict:
    scen, n, rep, n_perm, seed = task
    rng = np.random.default_rng([seed, list(SCENARIOS).index(scen), n, rep])
    wf = gtex()
    t = draw(wf, scen, n, rng)
    c, p_c, _ = G.coherence_test(t, wf, n_perm, rng)
    x, q = log_fractions(t, wf.genes)
    return dict(scenario=scen, n=n, rep=rep, C=c, p_C=p_c, **lr_test(x, q, wf, n_perm, rng))


def run(n_rep: int, n_perm: int, seed: int, jobs: int, out: Path) -> None:
    tasks = [(s, n, r, n_perm, seed) for s in SCENARIOS for n in NS for r in range(n_rep)]
    rows, t0 = [], time.time()
    with Pool(jobs, initializer=limit_threads, initargs=(1,)) as pool:
        for i, row in enumerate(pool.imap_unordered(one, tasks, chunksize=4)):
            rows.append(row)
            if (i + 1) % 200 == 0 or i + 1 == len(tasks):
                print(f"{i + 1}/{len(tasks)} replicates, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(out / "replicates.csv", index=False)


# ---- summary -------------------------------------------------------------------------------------------------
def summary(out: Path) -> None:
    d = pd.read_csv(out / "replicates.csv")
    d["call_C"] = d.p_C < ALPHA
    d["call_LR"] = (d.p_gene < ALPHA) & (d.p_shape < ALPHA)
    d["call_LR_gene"] = d.p_gene < ALPHA
    calls = ["call_C", "call_LR", "call_LR_gene"]
    rows = []
    for (s, n), g in d.groupby(["scenario", "n"]):
        r = dict(scenario=s, n=n, reps=len(g))
        for c in calls:
            k = int(g[c].sum())
            ci = binomtest(k, len(g)).proportion_ci()
            r.update({c: k / len(g), f"{c}_lo": ci.low, f"{c}_hi": ci.high})
        rows.append(r)
    rates = pd.DataFrame(rows)
    rates.to_csv(out / "rates.csv", index=False)
    calib = rates[rates.scenario.str.match(r"N[12]")]
    spec = rates[rates.scenario.isin(["N3", "N4"])]
    power = rates[rates.scenario.str.startswith("A")]
    diff = power.call_LR - power.call_C
    sign_p = binomtest(int((diff > 0).sum()), int((diff != 0).sum()), alternative="greater").pvalue if (diff != 0).any() else 1.0
    tests = pd.DataFrame([
        dict(test="H500.1", stat="C", value=calib.call_C.max(), passes=bool(calib.call_C.max() <= 0.08)),
        dict(test="H500.1", stat="LR", value=calib.call_LR.max(), passes=bool(calib.call_LR.max() <= 0.08)),
        dict(test="H500.2", stat="LR - C", value=(spec.call_LR - spec.call_C).max(),
             passes=bool((spec.call_LR - spec.call_C).max() <= 0.05)),
        dict(test="H500.3", stat="LR - C", value=diff.mean(), passes=bool(diff.mean() > 0 and sign_p < ALPHA),
             sign_p=sign_p),
    ])
    tests.to_csv(out / "tests.csv", index=False)
    print(rates.round(3).to_string(index=False))
    print(tests.to_string(index=False))


if __name__ == "__main__":
    ap = parser(__doc__)
    ap.add_argument("stage", choices=["run", "summary"])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--perm", type=int, default=1000)
    a = ap.parse_args()
    seed = 500 + a.seed
    out = OUT if a.subsample is None else OUT / "subsample"
    out.mkdir(parents=True, exist_ok=True)
    if a.stage == "run":
        reps, perm = (a.subsample, 50) if a.subsample is not None else (a.reps, a.perm)
        run(reps, perm, seed, a.jobs, out)
    summary(out)
