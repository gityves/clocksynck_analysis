"""A503: stage 1 in two steps, detection (LR', A501) then a tolerance check of the waveform shape.

Misfit M: relative error of the per-gene loadings the projection implies (leave-one-gene-out state, loadings weighted
by the sampled state covariance and by 1 / residual variance), against a parametric-bootstrap null generated with
plausible shapes (`waveform.panel()` + mouse, the A460 set). Misfit call: p_fit < 0.05.

  sim      stage A, simulation grid                 -> output/sim_replicates.csv, sim_rates.csv, sim_tests.csv
  fetal    stage B, the A502 fetal tables (only after stage A passes H503.1-2)   -> output/fetal.csv
"""
from __future__ import annotations

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from clocksync import simulate as sim
from clocksync.config import limit_threads
from clocksync.stages import bh
from clocksync.waveform import Waveform, gtex, mouse, panel

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(EXP / "A500_pattern_likelihood" / "scripts"))
from common.cli import parser  # noqa: E402
from a500 import DEPTH, TAU_GENE, log_fractions, lr_test  # noqa: E402

OUT = HERE.parent / "output"
ALPHA, N_BOOT = 0.05, 500
AMPS, NS = (1.0, 1.5), (20, 40, 70)
WINDOWS = {"day": None, "hospital": (8.0, 18.0)}
SHAPES = ("F0", "F1", "F2r5", "F2r3", "F2a", "F3")


# ---- shapes ----------------------------------------------------------------------------------------------------
def tolerance_set() -> list[Waveform]:
    """The 31 tolerance shapes, amplitudes rescaled to the global norm, in the global gene order."""
    g = gtex()
    out = []
    for name in panel() + ["mouse"]:
        w = (mouse() if name == "mouse" else gtex(name)).subset(g.genes)
        out.append(Waveform(g.genes, w.amp * np.linalg.norm(g.amp) / np.linalg.norm(w.amp), w.psi, g.mesor, None, name))
    return out


# ---- misfit ----------------------------------------------------------------------------------------------------
def _centre(x: np.ndarray, q: np.ndarray) -> np.ndarray:
    x = x - x.mean(1, keepdims=True)
    for s in np.unique(q):
        x[q == s] -= x[q == s].mean(0)
    return x


def misfit(x: np.ndarray, q: np.ndarray, W: np.ndarray) -> tuple[float, dict]:
    """M of gene-centred, sample-centred data x against design W (G x 2); and the fitted parts for the bootstrap."""
    n, G = x.shape
    dof = n - len(np.unique(q))
    Wc = W - W.mean(0)
    H = np.linalg.solve(Wc.T @ Wc, Wc.T)  # 2 x G
    s = x @ H.T
    Phi = s.T @ s / dof
    beta, res = np.empty((G, 2)), np.empty(G)
    for g in range(G):
        k = np.arange(G) != g
        sg = x[:, k] @ np.linalg.solve(Wc[k].T @ Wc[k], Wc[k].T).T
        b = np.linalg.lstsq(sg, x[:, g], rcond=None)[0]
        beta[g], res[g] = b, np.sum((x[:, g] - sg @ b) ** 2) / max(dof - 2, 1)
    w = 1.0 / np.maximum(res, 1e-12)
    pw = np.einsum("gi,ij,gj->g", Wc, Phi, Wc)
    kappa = float(np.sum(w * np.einsum("gi,ij,gj->g", beta, Phi, Wc)) / np.sum(w * pw))
    if kappa <= 0:
        m = np.inf
    else:
        d = beta - kappa * Wc
        m = float(np.sum(w * np.einsum("gi,ij,gj->g", d, Phi, d)) / np.sum(w * kappa ** 2 * pw))
    r0 = np.sum((x - s @ Wc.T) ** 2, 0) / max(dof - 2, 1)
    ev, V = np.linalg.eigh(Phi - H @ np.diag(r0) @ H.T)
    Phi_true = (V * np.maximum(ev, 0)) @ V.T
    return m, dict(Phi=Phi_true, r0=r0, dof=dof)


def fit_test(x: np.ndarray, q: np.ndarray, W: np.ndarray, shapes: list, n_boot: int, rng) -> dict:
    """M, its tolerance-null p (shapes drawn uniformly per draw) and, as a descriptive, the strict (GTEx-only) p."""
    m, f = misfit(x, q, W)
    n, G = x.shape
    L = np.linalg.cholesky(f["Phi"] + 1e-12 * np.eye(2))

    def draw(Wgen):
        z = rng.standard_normal((n, 2)) @ L.T @ Wgen.T + rng.standard_normal((n, G)) * np.sqrt(f["r0"])
        return misfit(_centre(z, q), q, W)[0]

    tol = np.array([draw(shapes[rng.integers(len(shapes))].X) for _ in range(n_boot)])
    strict = np.array([draw(W) for _ in range(n_boot)])
    p = lambda nl: float((1 + np.sum(nl >= m)) / (1 + n_boot))
    return dict(M=m, p_fit=p(tol), p_strict=p(strict))


def stage1(x: np.ndarray, q: np.ndarray, wf: Waveform, shapes: list, n_perm: int, n_boot: int, rng) -> dict:
    xc = x - x.mean(1, keepdims=True)
    det = lr_test(xc, q, wf, n_perm, rng)
    return dict(lr2=det["lr"], p2_gene=det["p_gene"], p2_shape=det["p_shape"],
                **fit_test(_centre(x, q), q, wf.X, shapes, n_boot, rng))


# ---- stage A: simulation ---------------------------------------------------------------------------------------
def generating(shape: str, rng, ref: Waveform, tol: list) -> tuple[Waveform, list, str]:
    """(waveform that generates the data, the bootstrap tolerance set, label)."""
    G = len(ref.genes)
    if shape == "F1":
        i = int(rng.integers(len(tol)))
        return tol[i], tol[:i] + tol[i + 1:], tol[i].name
    psi, amp = ref.psi.copy(), ref.amp.copy()
    if shape in ("F2r5", "F2r3"):
        idx = rng.choice(G, 5 if shape == "F2r5" else 3, replace=False)
        psi[idx] += np.pi
    elif shape == "F2a":
        idx = rng.choice(G, 5, replace=False)
        amp[idx] *= 3.0 ** rng.choice([-1.0, 1.0], len(idx))
    return Waveform(ref.genes, amp, psi, ref.mesor, None, shape), tol, shape


def one(task) -> dict:
    shape, amp, window, n, rep, n_perm, n_boot, seed = task
    rng = np.random.default_rng([seed, SHAPES.index(shape), int(amp * 10), list(WINDOWS).index(window), n, rep])
    ref, tol = gtex(), tolerance_set()
    wgen, shapes, label = generating(shape, rng, ref, tol)
    load = rng.normal(0.0, 0.3, len(ref.genes)) if shape == "F3" else None
    win = WINDOWS[window]
    t, _ = sim.simulate(wgen, {"k": sim.Compartment()}, n=n, window_h=win or (0.0, 24.0), jitter_h=1.0 if win else 0.0,
                        amplitude=amp, depth=DEPTH, tau=TAU_GENE, shift_sd=0.0, shared_load=load,
                        seed=int(rng.integers(2 ** 31)))
    f = np.minimum(np.exp(rng.normal(-0.6, 0.5, len(t))), 1.0)
    genes = list(ref.genes)
    t[genes] = rng.binomial(t[genes].to_numpy(np.int64), f[:, None])
    t["depth"] = t.depth * f
    x, q = log_fractions(t, genes)
    return dict(shape=shape, amp=amp, window=window, n=n, rep=rep, generator=label,
                **stage1(x, q, ref, shapes, n_perm, n_boot, rng))


def sim_tasks(n_rep, n_perm, n_boot, seed):
    return [(s, a, w, n, r, n_perm, n_boot, seed) for s in SHAPES for a in AMPS for w in WINDOWS for n in NS
            for r in range(n_rep) if not (s == "F3" and w == "hospital")]


def run_sim(n_rep: int, n_perm: int, n_boot: int, seed: int, jobs: int, out: Path) -> None:
    tasks = sim_tasks(n_rep, n_perm, n_boot, seed)
    rows, t0 = [], time.time()
    with Pool(jobs, initializer=limit_threads, initargs=(1,)) as pool:
        for i, row in enumerate(pool.imap_unordered(one, tasks, chunksize=2)):
            rows.append(row)
            if (i + 1) % 200 == 0 or i + 1 == len(tasks):
                print(f"{i + 1}/{len(tasks)} replicates, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(out / "sim_replicates.csv", index=False)


def sim_summary(out: Path) -> pd.DataFrame:
    d = pd.read_csv(out / "sim_replicates.csv")
    d["detected"] = (d.p2_gene < ALPHA) & (d.p2_shape < ALPHA)
    d["misfit"] = d.p_fit < ALPHA
    d["misfit_strict"] = d.p_strict < ALPHA
    d["applicable"] = d.detected & ~d.misfit
    g = d.groupby(["shape", "amp", "window", "n"])
    rates = pd.DataFrame(dict(reps=g.size(), detected=g.detected.mean(), n_detected=g.detected.sum(),
                              applicable=g.applicable.mean(),
                              misfit_given_detected=g.apply(lambda e: e.misfit[e.detected].mean()),
                              strict_misfit_given_detected=g.apply(lambda e: e.misfit_strict[e.detected].mean()),
                              median_M=g.M.median())).reset_index()
    rates.to_csv(out / "sim_rates.csv", index=False)
    ok = rates.n_detected >= 40
    f0, f1, f3 = (rates[(rates["shape"] == s) & ok] for s in ("F0", "F1", "F3"))
    r5 = rates[(rates["shape"] == "F2r5") & (rates.amp == 1.5) & rates.n.isin([40, 70])]
    tests = pd.DataFrame([
        dict(test="H503.1", value=f0.misfit_given_detected.max(), cells=len(f0),
             passes=bool(len(f0) and f0.misfit_given_detected.max() <= 0.08)),
        dict(test="H503.2", value=f1.misfit_given_detected.max(), cells=len(f1),
             passes=bool(len(f1) and f1.misfit_given_detected.max() <= 0.10)),
        dict(test="H503.3", value=r5.applicable.max(), cells=len(r5), passes=bool(r5.applicable.max() <= 0.20)),
        dict(test="H503.4", value=f3.misfit_given_detected.max(), cells=len(f3),
             passes=bool(len(f3) and f3.misfit_given_detected.max() <= 0.15)),
    ])
    tests.to_csv(out / "sim_tests.csv", index=False)
    print(rates.round(3).to_string(index=False))
    print(tests.to_string(index=False))
    return tests


# ---- stage B: fetal ----------------------------------------------------------------------------------------------
def fetal(out: Path, n_perm: int = 2000, n_boot: int = 2000) -> None:
    tests = pd.read_csv(out / "sim_tests.csv").set_index("test")
    if not (tests.passes["H503.1"] and tests.passes["H503.2"]):
        raise SystemExit("stage A: H503.1 or H503.2 failed; stage B is not run (registered)")
    sys.path.insert(0, str(EXP / "A502_fetal_likelihood" / "scripts"))
    import a502
    tol, rows = tolerance_set(), []
    for run in ("e2b_fetal", "fetal_adrenal"):
        t, wf = a502.capture(run)
        for i, (k, tk) in enumerate(t.groupby("compartment", sort=True)):
            x, q = log_fractions(tk, wf.genes)
            rows.append(dict(run=run, compartment=k, n=len(tk),
                             **stage1(x, q, wf, tol, n_perm, n_boot, np.random.default_rng([503, i, len(run)]))))
    d = pd.DataFrame(rows)
    d["p2"] = d[["p2_gene", "p2_shape"]].max(1)
    d["p2_adj"] = d.groupby("run").p2.transform(lambda p: bh(p.to_numpy(float)))  # as A502
    d["detected"] = d.p2_adj < ALPHA
    d["verdict"] = np.where(~d.detected, "not detected",
                            np.where(d.p_fit < ALPHA, "clock-like, shape outside tolerance", "projection applicable"))
    d.to_csv(out / "fetal.csv", index=False)
    print(d.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = parser(__doc__)
    ap.add_argument("stage", choices=["sim", "fetal"])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--perm", type=int, default=1000)
    ap.add_argument("--boot", type=int, default=N_BOOT)
    a = ap.parse_args()
    out = OUT if a.subsample is None else OUT / "subsample"
    out.mkdir(parents=True, exist_ok=True)
    if a.stage == "sim":
        reps, perm, boot = (a.subsample, 50, 50) if a.subsample is not None else (a.reps, a.perm, a.boot)
        run_sim(reps, perm, boot, 503 + a.seed, a.jobs, out)
        sim_summary(out)
    else:
        fetal(out)
