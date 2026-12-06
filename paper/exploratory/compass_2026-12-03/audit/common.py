"""Synthetic cohorts for the compass audit (2026-12-06). Throwaway code: synthetic data only, no paper data.

Every cohort is built with `clocksync.simulate.simulate` (clock genes) and `test_compass._genome` (non-clock genes),
as the audit prompt asks. Arms are simulated separately with the same compartment means (mesor_sd 0), as
`test_compass._arms` does, so that a planted change is the only difference between them.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
OUT = HERE / "output"
sys.path[:0] = [str(ROOT / "clocksync" / "tests")]

import clocksync as cs  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from test_compass import _genome  # noqa: E402

WF = cs.gtex()
GENES = list(WF.genes)
ANCHORS = ("fibroblast", "endothelial cell", "pericyte")


def genome(t: pd.DataFrame, n: int = 1500, seed: int = 1, tau: float | None = None) -> pd.DataFrame:
    """`_genome` (non-clock genes, row-level noise SD 0.2), or with noise SD `tau` when given."""
    if tau is None:
        return _genome(t, n, seed)
    from clocksync._core.controls import RESPONSIVE_GENES
    rng = np.random.default_rng(seed)
    lf = np.log(t[GENES].to_numpy(float).mean(0) / t.depth.mean())
    names = list(RESPONSIVE_GENES) + [f"G{i}" for i in range(n - len(RESPONSIVE_GENES))]
    mu = rng.uniform(lf.min() - 1, lf.max() + 1, len(names))
    eta = rng.normal(0, tau, (len(t), len(names)))
    x = rng.poisson(t.depth.to_numpy()[:, None] * np.exp(mu + eta)).astype(float)
    return pd.concat([t.reset_index(drop=True), pd.DataFrame(x, columns=names)], axis=1)


def arms(base: dict, change: dict | None = None, n=(60, 60), windows=((0, 24), (0, 24)), seed: int = 0,
         tau: float = 0.05, depth: float = 2e6, labels=("control", "case"), n_genes: int = 1500,
         with_genome: bool = True):
    """Two (or more) arms simulated separately with the same compartment means.

    base: {compartment: (amplitude, phase_h, psi[, coupled])}, phase in hours (> 0: later).
    change: {arm label: {compartment: dict(amp=factor, shift_h=hours later, psi=factor)}}; arms not listed keep base.
    Returns (table with a `donor` column and genome-wide genes, donors table with `status`)."""
    change = change or {}
    parts = []
    for j, (arm, nn, w) in enumerate(zip(labels, n, windows)):
        comps = {}
        for k, spec in base.items():
            amp, ph, psi = spec[:3]
            coupled = spec[3] if len(spec) > 3 else True
            c = change.get(arm, {}).get(k, {})
            a = amp * c.get("amp", 1.0)
            sh = ph + c.get("shift_h", 0.0)
            comps[k] = Compartment(a * np.exp(-1j * sh / HOURS), psi * c.get("psi", 1.0), coupled=coupled,
                                   mesor_sd=0)
        t, _ = simulate(WF, comps, n=nn, window_h=w, seed=seed * 7 + j, depth=depth, tau=tau)
        parts.append(t.assign(resection=f"{arm[:3]}{j}_" + t.resection))
    t = pd.concat(parts, ignore_index=True)
    lab = {f"{arm[:3]}{j}_": arm for j, arm in enumerate(labels)}
    donors = pd.Series({r: lab[r.split("_")[0] + "_"] for r in t.resection.unique()}, name="status").to_frame()
    if with_genome:
        t = genome(t, n_genes, seed=seed + 101, tau=None if tau == 0.05 else tau)
    return t.rename(columns={"resection": "donor"}), donors


ORGANS5 = {"fibroblast": (1.0, 0.0, 0.08), "endothelial cell": (0.9, 0.0, 0.08), "pericyte": (0.8, 0.0, 0.08),
           **{f"organ{i}": (0.8, float(i - 2), 0.08) for i in range(5)}}  # organs at -2 ... +2 h (test `_arms`)


def big(n_donors: int = 150, n_comp: int = 30, n_genes: int = 1500, seed: int = 0, window=(8, 18), tau: float = 0.2,
        planted: bool = True):
    """Profiling cohort: 3 stromal anchors and n_comp - 3 other compartments (amplitudes 0.3-1.1, phases -2 ... +2 h,
    own noise 0.05-0.3, three uncoupled), two arms of n_donors / 2 sampled in `window`; in the case arm one compartment
    is quieter (x 0.5), one 2 h later and one noisier (psi x 3), so that stage 4 makes calls (the shape bracket and the
    core-loop check run on called axes only)."""
    rng = np.random.default_rng([seed, 99])
    base = {"fibroblast": (1.0, 0.0, 0.05), "endothelial cell": (0.9, 0.3, 0.05), "pericyte": (0.8, -0.3, 0.08)}
    for i in range(n_comp - 3):
        base[f"type{i:02d}"] = (float(rng.uniform(0.3, 1.1)), float(rng.uniform(-2, 2)), float(rng.uniform(0.05, 0.3)),
                                i not in (24, 25, 26))
    change = {"case": {"type00": dict(amp=0.5), "type01": dict(shift_h=2.0), "type02": dict(psi=3.0)}} if planted \
        else {}
    return arms(base, change, n=(n_donors // 2, n_donors - n_donors // 2), windows=(window, window), seed=seed,
                tau=tau, n_genes=n_genes)
