"""A476 exploratory (2026-12-10): can the host's ring centre be recovered at hospital hours well enough to give absolute
host amplitudes and phases (not relative to a mean-centred arc)?

Simulated cohorts as `sim5_hours` (five anchors with their own amplitudes, phases and noise; donors sampled in a
window), with the truth kept: each donor's internal time, the ring's centre on the clock plane (the projected state
of the rhythm-free expression, mesor only) and the host's true amplitude. The host is the mean of the anchors' clock-
plane states. Centres compared:
- "mean": the cohort mean of the host states (compass's centring);
- "kasa": algebraic circle fit (`moments.circle_centre`);
- "geom": geometric least-squares circle fit (sum of squared distances to the circle), started at the Kasa centre.
Readouts per replicate: centre error |c - c_true| / R_true; amplitude ratio (median |h - c|) / R_true; phase error
(SD over donors of the angle of h - c minus the true phase, after removing its circular mean; h).

    RUN_CAP_GB=10 paper/common/run.sh .../centre_check.py --reps 100 --jobs 15
Output: ../output/centre_check.csv (per configuration and method: medians over replicates)
"""

from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import sim
import sim5
from clocksync.moments import _states, circle_centre
from clocksync.waveform import HOURS

#           window (h)   anchors psi  donors
CONFIGS = {"base": ((8, 18), 5, 1.0, 120), "w6": ((9, 15), 5, 1.0, 120), "a4": ((8, 18), 4, 1.0, 120),
           "a2": ((8, 18), 2, 1.0, 120), "psi2": ((8, 18), 5, 2.0, 120), "n60": ((8, 18), 5, 1.0, 60),
           "n300": ((8, 18), 5, 1.0, 300), "w14": ((6, 20), 5, 1.0, 120), "clock": ((0, 24), 5, 1.0, 120)}


def geom_centre(z: np.ndarray, c0: complex) -> complex:
    """Geometric circle fit: minimise sum (|z - c| - R)^2 over (c, R), from the Kasa centre."""
    r0 = float(np.mean(np.abs(z - c0)))
    f = lambda p: np.abs(z - complex(p[0], p[1])) - p[2]  # noqa: E731
    s = least_squares(f, [c0.real, c0.imag, r0])
    return complex(s.x[0], s.x[1])


def replicate(cfg: str, seed: int) -> list:
    (lo, hi), n_anc, psi, n = CONFIGS[cfg]
    rng = np.random.default_rng([seed, 5])
    wf, G = sim.WF, len(sim.WF.genes)
    t = rng.uniform(lo, hi, n) + rng.normal(0, 1.0, n)
    mes = np.asarray(wf.mesor, float)
    anchors = sim5.ANCHORS[:n_anc]
    rows, base_rows = [], []
    for name in anchors:
        c = sim5.COMPS[name]
        off = rng.normal(0.0, c.mesor_sd, G)
        base_rows.append([name, name, 2e6, *(2e6 * np.exp(mes + off))])  # rhythm-free expectation: the ring centre
        for si in range(n):
            zc = complex(c.z) * np.exp(1j * t[si] / HOURS)
            beta = np.array([zc.real, zc.imag]) + rng.normal(0.0, np.sqrt(c.psi * psi), 2)
            lr = mes + off + wf.X @ beta + rng.normal(0, 0.05, G) + rng.normal(0, 0.2)
            rows.append([f"d{si:03d}", name, 2e6, *rng.poisson(2e6 * np.exp(lr))])
    cols = ["donor", "compartment", "depth", *wf.genes]
    tab = pd.DataFrame(rows, columns=cols)
    both = pd.concat([tab, pd.DataFrame(base_rows, columns=cols)], ignore_index=True)
    xs, _ = _states(both, wf)  # one projector for the observed rows and the centre rows
    x = pd.Series(xs[: len(tab)], index=pd.MultiIndex.from_arrays([tab.compartment, tab.donor]))
    h = x.groupby(level=1).mean().to_numpy(complex)  # host: mean of the anchors' states per donor
    c_true = complex(np.mean(xs[len(tab):]))
    # true host amplitude: the projected ring radius of the mean anchor (noise-free states at two quarter phases)
    zbar = np.mean([complex(sim5.COMPS[a].z) for a in anchors])
    r_true = float(np.median(np.abs(h - c_true)))  # reference radius; its own scatter is noise around the ring
    truth_phase = (t / HOURS + np.angle(zbar)) % (2 * np.pi)
    out = []
    cents = {"mean": complex(np.mean(h)), "kasa": circle_centre(h)}
    cents["geom"] = geom_centre(h, cents["kasa"])
    for m, c in cents.items():
        ang = np.angle(h - c)
        d = np.angle(np.exp(1j * (ang - truth_phase)))
        d = np.angle(np.exp(1j * (d - np.angle(np.mean(np.exp(1j * d))))))
        out.append(dict(config=cfg, seed=seed, method=m, centre_err=abs(c - c_true) / r_true,
                        amp_ratio=float(np.median(np.abs(h - c))) / r_true, phase_sd_h=float(np.std(d)) * HOURS))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=15)
    a = ap.parse_args()
    sim.limit_threads(1)
    from joblib import Parallel, delayed
    rows = Parallel(n_jobs=a.jobs)(delayed(replicate)(c, s) for c in CONFIGS for s in range(a.reps))
    d = pd.DataFrame([r for rr in rows for r in rr])
    r = d.groupby(["config", "method"])[["centre_err", "amp_ratio", "phase_sd_h"]].median().round(3)
    r.to_csv(sim.OUT / "centre_check.csv")
    print(r.unstack("method").to_string())


if __name__ == "__main__":
    main()
