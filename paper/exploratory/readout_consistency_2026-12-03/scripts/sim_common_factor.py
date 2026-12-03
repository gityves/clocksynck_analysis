"""Synthetic check of the common-term model (`common_factor_gtex.py`): 40 tissues with the A459 timed z and w (aggregates),
own noise from the A459 F statistics, a shared donor deviation (SD 2 h), and optionally a shared non-clock line (fixed
in-plane direction, the 4.9 h axis of the GTEx whole-day fit, variance 0.34 in state units, loading 1 in every tissue).
Models A (one factor) and B (+ common S_g) fitted on pair cross-covariances; compression slope of the offsets against
the generating truth; whole day and 08-18 h; with and without the line.

    sim_common_factor.py [n_pop]      -> output/sim_common_factor.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import common_factor_gtex as CF  # noqa: E402

W = 2 * np.pi / 24
ROOT = HERE.parents[3]
T = pd.read_csv(ROOT / "paper/exploratory/A459_waveform_ellipse/output/timed/tissues.csv", index_col=0)
n_pop = int(sys.argv[1]) if len(sys.argv) > 1 else 4
tissues = list(T.index)
K = len(tissues)
brain = np.array([t.startswith("Brain") for t in tissues])
R = np.exp(-(2.0 * W) ** 2 / 2)
z_true = (T.z_abs * np.exp(1j * T.z_arg_h * W)).to_numpy(complex) / R
w_true = (T.w_abs * np.exp(1j * T.w_arg_h * W)).to_numpy(complex) / R
s2 = (T.n * T.e ** 2 * T.z_abs ** 2 / (2 * T.F)).to_numpy()
psi = np.maximum(s2 - (np.abs(z_true) ** 2 + np.abs(w_true) ** 2) * (1 - R ** 2) / 2, 0.05 * s2)
u = np.array([np.cos(4.926 / CF.HOURS), np.sin(4.926 / CF.HOURS)])


class D:  # minimal stand-in for clocksync's Data (states, donors, compartments)
    def __init__(self, beta, res, comp):
        self.beta, self.resection, self.compartment = beta, res, comp


def centred_offsets(z):
    a = np.angle(z * np.exp(-1j * np.angle(np.mean(np.exp(1j * np.angle(z))))))
    return (a - a.mean()) * CF.HOURS


rows = []
truth = pd.Series(centred_offsets(z_true), index=tissues)
for pop in range(n_pop):
    for line in (0.0, 0.34):
        rng = np.random.default_rng([4631, pop])
        N = 244
        t = np.where(rng.random(N) < 0.35, rng.vonmises(14 * W, 1.2, N) * CF.HOURS, rng.uniform(0, 24, N)) % 24
        F = np.exp(rng.normal(0, 0.15, N)) * np.exp(1j * (W * t + rng.normal(0, 2.0 * W, N)))
        g = rng.normal(0, np.sqrt(line), N)
        has_brain = rng.random(N) < 170 / 244
        beta, res, comp = [], [], []
        for k in range(K):
            p = min(T.n.iloc[k] / (170 if brain[k] else 244), 1)
            for s in np.flatnonzero((rng.random(N) < p) & (has_brain if brain[k] else True)):
                b = z_true[k] * F[s] + w_true[k] * np.conj(F[s])
                beta.append([b.real, b.imag] + rng.normal(0, np.sqrt(psi[k]), 2) + g[s] * u)
                res.append(s)
                comp.append(tissues[k])
        beta, res, comp = np.array(beta), np.array(res), np.array(comp)
        for design in ("full", "window"):
            keep = np.isin(res, np.flatnonzero((t >= 8) & (t < 18))) if design == "window" else np.ones(len(res), bool)
            comps, pairs = CF.pair_covariances(D(beta[keep], res[keep], comp[keep]))
            ref = comps.index(pd.Series(comp[keep]).value_counts().idxmax())
            blk = [i for i, c in enumerate(comps) if c.startswith("Brain")]
            for model in ("A", "B", "Bb"):
                f = CF.fit(comps, pairs, ref, model, rng, n_start=3, block=blk)
                est = pd.Series(centred_offsets(f["z"]), index=comps)
                tc = truth.loc[comps] - truth.loc[comps].mean()
                err = (est - tc + 12) % 24 - 12
                rows.append(dict(pop=pop, line=line, design=design, model=model, tr_Sg=float(np.trace(f["Sg"])),
                                 compression_slope=np.polyfit(tc, err, 1)[0], median_abs_err_h=err.abs().median(),
                                 brain_minus_other_h=err[est.index.str.startswith("Brain")].mean()
                                 - err[~est.index.str.startswith("Brain")].mean()))
                print(rows[-1], flush=True)
S = pd.DataFrame(rows)
S.to_csv(HERE.parent / "output" / f"sim_common_factor{sys.argv[2] if len(sys.argv) > 2 else ''}.csv", index=False)
print(S.groupby(["design", "line", "model"])[["tr_Sg", "compression_slope", "median_abs_err_h", "brain_minus_other_h"]]
      .agg(["mean", "std"]).round(3).to_string())
