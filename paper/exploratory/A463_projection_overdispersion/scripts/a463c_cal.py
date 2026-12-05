"""A463c, B3 calibration: the shrinkage kappa of the estimated gene noise (E1_cal: V + kappa tau2_k L_k L_k') that removes
E1_est's over-correction at the design of the A440 c_HIGH vs fibroblast comparison. Synthetic data only.

    a463c_cal.py [--jobs 4] [--reps 50] [--check]

Design (fixed from files before any E1_cal value; A463c registration):
  n      50      median patients of the 8 read rows (c_HIGH cancer cells, fibroblasts; BRCA, COAD, ESCA, OV) of
                 output/stageB/B3/none/a440/decomposition.csv
  depth  8.5e6   median depth of those rows (output/stageB/B3/a440_depth.csv, epi_high and fibroblast)
  tau2   0.253   median tau2 of the stage-A tumour malignant and fibroblast rows (output/stageA_sc.csv, 12 rows; ESCA and
                 OV are not in stage A); gene-noise sd 0.503, above the A463 stage-1 grid (max 0.35)
  window "hh"    hospital-hours host window (surgical samples), as A463's hospital-hours cells
Cohort: the A463 stage-1 cohort of 8 compartments (`a463_sim.compartments`). Each draw is simulated once and fitted at
every kappa on 0.30-1.00 by 0.05 (common random numbers) and at kappa 0 (E0). Readouts per kappa: median over draws and
compartments of the c bias and of the psi ratio. kappa = the value with |median c bias| closest to 0; accepted if
|median c bias| <= 0.02 and median psi ratio in [0.85, 1.15] (registered), otherwise E1_cal is not used for B3.
Outputs: output/A463c/b3cal/{draws.csv.gz, kappa.csv, decision.csv}.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1].parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a463_sim as S  # noqa: E402
from clocksync import waveform as wf  # noqa: E402
from clocksync._core.study import Study  # noqa: E402
from clocksync.simulate import simulate  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from common import cli  # noqa: E402

OUT = HERE.parent / "output" / "A463c" / "b3cal"
DESIGN = dict(n=50, depth=8.5e6, tau2=0.253, window="hh")
KAPPAS = [0.0] + [round(k, 2) for k in np.arange(0.30, 1.0001, 0.05)]
C_TOL, PSI_LO, PSI_HI = 0.02, 0.85, 1.15


def one(rep: int, seed: int) -> list:
    W = wf.gtex()
    comps = S.compartments()
    tab, t = simulate(W, comps, n=DESIGN["n"], window_h=S.WINDOWS[DESIGN["window"]], depth=DESIGN["depth"],
                      tau=float(np.sqrt(DESIGN["tau2"])), seed=seed * 100003 + rep)
    f = np.exp(1j * t / HOURS)
    host_var = np.var(f.real) + np.var(f.imag)
    st = Study(tab, W, ref="k0")
    V0, tau2 = st.V.copy(), st.gene_noise
    rows = []
    for kappa in KAPPAS:
        st.V = V0 + np.stack([kappa * tau2[k] * st.L[k] @ st.L[k].T for k in st.compartment])
        tb = st.fit().table()
        for k, c in comps.items():
            s = abs(complex(c.z)) ** 2 * host_var
            rows.append(dict(rep=rep, kappa=kappa, compartment=k, tau2_hat=tau2[k], psi_true=c.psi,
                             psi_hat=tb.loc[k].psi, c_true=s / (s + 2 * c.psi), c_hat=tb.loc[k].coupling))
    return rows


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--reps", type=int, default=50)
    ap.add_argument("--check", action="store_true", help="3 draws, output tagged _check")
    args = ap.parse_args()
    cli.setup(args)
    OUT.mkdir(parents=True, exist_ok=True)
    reps = 3 if args.check else args.reps
    t0 = time.time()
    print(f"A463c B3 calibration: {reps} draws x {len(KAPPAS)} kappas, design {DESIGN}", flush=True)
    out = Parallel(n_jobs=args.jobs)(delayed(one)(r, args.seed) for r in range(reps))
    d = pd.DataFrame([x for o in out for x in o]).assign(seed=args.seed)
    d["c_bias"], d["psi_ratio"] = d.c_hat - d.c_true, d.psi_hat / d.psi_true
    k = d.groupby("kappa").agg(c_bias=("c_bias", "median"), psi_ratio=("psi_ratio", "median"),
                               boundary=("psi_hat", lambda x: float((x < 1e-6).mean())),
                               tau2_hat=("tau2_hat", "median"), draws=("rep", "nunique")).reset_index()
    grid = k[k.kappa > 0]
    best = grid.loc[grid.c_bias.abs().idxmin()]
    ok = bool(abs(best.c_bias) <= C_TOL and PSI_LO <= best.psi_ratio <= PSI_HI)
    dec = pd.DataFrame([dict(kappa=best.kappa, c_bias=best.c_bias, psi_ratio=best.psi_ratio, accepted=ok,
                             tau2_true=DESIGN["tau2"], **{f"design_{a}": v for a, v in DESIGN.items() if a != "tau2"})])
    tag = "_check" if args.check else ""
    d.to_csv(OUT / f"draws{tag}.csv.gz", index=False)
    k.to_csv(OUT / f"kappa{tag}.csv", index=False)
    dec.to_csv(OUT / f"decision{tag}.csv", index=False)
    print(k.round(4).to_string(index=False), "\n", dec.round(4).to_string(index=False),
          f"\n{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
