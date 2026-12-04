"""A463 stage 1: does the Poisson-only projection covariance V push extra-Poisson gene noise into psi (own noise) and
bias the coupling c down, and does adding an estimated gene-noise term to V remove the bias? Synthetic data only.

    a463_sim.py --stage check | score  [--jobs 4] [--reps 50]

Cohorts from `clocksync.simulate.simulate` (8 compartments, known z, psi; per-gene log-normal noise of sd `gene_sd` on
the log rate = extra-Poisson noise). Each draw is fitted three times with the joint factor model (`Study`):
  E0      V as shipped: L diag(1/n) L' (Poisson only)
  E1_est  V + tau2_k L_k L_k', tau2_k estimated per compartment from the off-plane residual of the log fractions
  E1_fix  V + 0.05 L_k L_k' (the tau2 already used in the gene weights)
Readouts per (cell, estimator, compartment): psi ratio (estimate / truth), c bias (estimate - truth), offset error (h),
amplitude error |log2|, boundary rate (psi_hat < 1e-6). `check`: the no-noise cell only (code check of A463).
Outputs: output/stage1_draws.csv.gz (one row per draw x estimator x compartment), output/stage1_summary.csv.
"""

from __future__ import annotations

import itertools
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

from clocksync import waveform as wf  # noqa: E402
from clocksync._core.plane import FLOOR, log_fraction  # noqa: E402
from clocksync._core.study import Study  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from common import cli  # noqa: E402

OUT = HERE.parent / "output"
AMP = [1.0, 0.8, 1.2, 0.6, 1.0, 0.9, 0.7, 1.1]
OFF_H = [0.0, -2.0, 1.0, 3.0, -1.0, 2.0, 0.5, -3.0]
PSI = [0.02, 0.02, 0.1, 0.4, 0.02, 0.1, 0.4, 0.1]
GRID = dict(gene_sd=[0.0, 0.1, 0.2, 0.35], depth=[2e5, 2e6, 2e7], n=[40, 100], window=["full", "hh"])
ROBUST = [dict(gene_sd=0.2, depth=2e6, n=100, window="hh", misfit=m) for m in ("shape", "shared")]
WINDOWS = {"full": (0.0, 24.0), "hh": (8.0, 18.0)}
TAU2_FIX = 0.05


def compartments(misfit=None) -> dict:
    shift = {"PER3": 2.0, "NR1D2": -2.0} if misfit == "shape" else None
    return {f"k{j}": Compartment(z=a * np.exp(1j * o / HOURS), psi=p, gene_shift_h=shift)
            for j, (a, o, p) in enumerate(zip(AMP, OFF_H, PSI))}


def gene_noise(st: Study) -> dict:
    """Method-of-moments extra-Poisson variance tau2_k (log scale, per gene) of each compartment: variance of the
    off-plane residual Q y (Q = (I - X~ L) P removes the common shift and the clock plane exactly) minus its Poisson
    part, over tr(Q Q')."""
    Xc = (np.eye(len(st.genes)) - 1.0 / len(st.genes)) @ st.waveform.X
    P = np.eye(len(st.genes)) - 1.0 / len(st.genes)
    out = {}
    for k, L in st.L.items():
        i = st.compartment == k
        y = log_fraction(st.counts[i], st.depth[i])
        y = y - y.mean(0)
        Q = (np.eye(len(st.genes)) - Xc @ L) @ P
        r = y @ Q.T
        N = len(y)
        pois = np.einsum("ag,pg,ag->", Q, 1.0 / np.maximum(st.counts[i], FLOOR), Q) * (N - 1) / N
        out[k] = max(0.0, (np.sum(r ** 2) - pois) / ((N - 1) * np.trace(Q @ Q.T)))
    return out


def one(cell: dict, rep: int, seed: int) -> list:
    rng_seed = seed * 100003 + rep
    W = wf.gtex()
    comps = compartments(cell.get("misfit"))
    tab, t = simulate(W, comps, n=cell["n"], window_h=WINDOWS[cell["window"]], depth=cell["depth"],
                      tau=cell["gene_sd"], shared_sd=0.1 if cell.get("misfit") == "shared" else 0.0, seed=rng_seed)
    f = np.exp(1j * t / HOURS)
    host_var = np.var(f.real) + np.var(f.imag)
    st = Study(tab, W, ref="k0")
    V0 = st.V.copy()
    tau2 = gene_noise(st)
    extra = {"E0": {k: 0.0 for k in st.L}, "E1_est": tau2, "E1_fix": {k: TAU2_FIX for k in st.L}}
    rows = []
    for est, add in extra.items():
        st.V = V0 + np.stack([add[k] * st.L[k] @ st.L[k].T for k in st.compartment])
        tb = st.fit().table()
        for j, (k, c) in enumerate(comps.items()):
            z = complex(c.z)
            s = abs(z) ** 2 * host_var
            r = tb.loc[k]
            d_off = np.angle(np.exp(1j * (r.offset_h - OFF_H[j]) / HOURS)) * HOURS
            rows.append(dict(**{k_: v for k_, v in cell.items()}, rep=rep, estimator=est, compartment=k,
                             psi_true=c.psi, psi_hat=r.psi, c_true=s / (s + 2 * c.psi), c_hat=r.coupling,
                             off_err_h=d_off if k != "k0" else np.nan,
                             amp_err=abs(np.log2(r.amplitude / abs(z))) if k != "k0" else np.nan,
                             tau2_hat=tau2[k], tau2_true=cell["gene_sd"] ** 2))
    return rows


def summarise(d: pd.DataFrame) -> pd.DataFrame:
    d = d.assign(psi_ratio=d.psi_hat / d.psi_true, c_bias=d.c_hat - d.c_true, boundary=d.psi_hat < 1e-6,
                 cell=d.misfit.fillna("none"))
    keys = ["cell", "gene_sd", "depth", "n", "window", "estimator"]
    return d.groupby(keys).agg(psi_ratio=("psi_ratio", "median"), c_bias=("c_bias", "median"),
                               off_rmse_h=("off_err_h", lambda x: float(np.sqrt(np.nanmean(x ** 2)))),
                               amp_err=("amp_err", "median"), boundary=("boundary", "mean"),
                               tau2_hat=("tau2_hat", "median"), tau2_true=("tau2_true", "first"),
                               draws=("rep", "nunique")).reset_index()


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=["check", "score"], required=True)
    ap.add_argument("--reps", type=int, default=50)
    args = ap.parse_args()
    cli.setup(args)
    OUT.mkdir(parents=True, exist_ok=True)
    keys = list(GRID)
    cells = [dict(zip(keys, v), misfit=None) for v in itertools.product(*GRID.values())]
    if args.stage == "check":
        cells = [dict(gene_sd=0.0, depth=2e7, n=100, window="full", misfit=None)]
    else:
        cells += ROBUST
    jobs = [(c, r) for c in cells for r in range(args.reps)]
    t0 = time.time()
    print(f"A463 stage 1 {args.stage}: {len(cells)} cells x {args.reps} draws = {len(jobs)} fits x 3", flush=True)
    rows = []
    for b in range(0, len(jobs), 200):  # batches: progress in the log at least every few minutes
        out = Parallel(n_jobs=args.jobs)(delayed(one)(c, r, args.seed) for c, r in jobs[b:b + 200])
        rows += [x for o in out for x in o]
        print(f"  {min(b + 200, len(jobs))}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    d = pd.DataFrame(rows)
    s = summarise(d)
    tag = "" if args.stage == "score" else "_check"
    d.to_csv(OUT / f"stage1_draws{tag}.csv.gz", index=False)
    s.to_csv(OUT / f"stage1_summary{tag}.csv", index=False)
    print(s.to_string(), flush=True)


if __name__ == "__main__":
    main()
