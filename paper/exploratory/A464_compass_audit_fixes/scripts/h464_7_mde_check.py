"""A464 H464.7: `mde_check.py` (compass_2026-12-03) rerun with gene-level noise TAU = 0.35 for clock and non-clock genes
alike, after the A464 stage-B defaults; otherwise unchanged. Original docstring:

SOFTWARE CALIBRATION of compass's detection limits (port plan A7, 2026-12-05). Simulated cohorts only (known truth);
no paper data.

Question: does a change of the size compass prints as "detectable (80 %)" get called in about 80 % of data sets? The
limit is analytic, (z threshold + z_0.8) x the SD of the estimate's permutation null, with the threshold the larger of
1.96 and the gene-set families' 95th percentile of |z| (`compass._mde`). Each cohort: hospital-hours sampling (08-18 h),
three stromal anchors, a well-coupled organ and a weakly coupled T cell, 1,500 non-clock genes without a rhythm, 120
donors in two arms with no difference. compass (fast mode) gives each target's limit per axis; the limit times m is
then spiked into the case arm of that target by count thinning (`power.spike`: amplitude down, coupling down, offset
earlier, own noise up), the contrast is rerun (aligned label permutations), and a detection is p < 0.05 (unadjusted:
the exploratory tier's best case) with |z| above the base run's gene-set percentile and the planted sign.
m = 0 (the null), 0.5, 1 (expected about 0.8), 1.5.

    RUN_CAP_GB=20 paper/common/run.sh mde_check.py --stage sim --reps 40 --jobs 8
    python mde_check.py --stage score
Outputs: ../output/mde_check/{draws.csv, rates.csv}
"""

import argparse
import importlib
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(ROOT / "paper"), str(ROOT / "clocksync" / "tests")]
import clocksync as cs  # noqa: E402
from clocksync import power  # noqa: E402
from clocksync import stats as S  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
import functools  # noqa: E402
import os  # noqa: E402
AMP = float(os.environ.get("A466_AMP", "1"))  # A466: every compartment's clock amplitude (1 in A464)
if AMP != 1:
    simulate = functools.partial(simulate, amplitude=AMP)
from test_compass import _genome  # noqa: E402,F401
sys.path.insert(0, str(HERE.parents[1] / "compass_2026-12-03" / "audit"))
from common import genome  # noqa: E402

C = importlib.import_module("clocksync.compass")
OUT = HERE.parent / "output" / "h464_7" / "mde_check"
TAU = 0.35
WF = cs.gtex()
ANCHORS = ["fibroblast", "endothelial cell", "pericyte"]
COMPS = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9, 0.05),
         "pericyte": Compartment(0.8, 0.08), "organ": Compartment(0.8 * np.exp(0.3j), 0.08, mesor_sd=0),
         "T cell": Compartment(0.6, 0.15)}
TARGETS = ("organ", "T cell")
COLS = dict(volume=("log_z2_ratio", "p_log_z2", -1), coupling=("d_star", "p_star", -1),
            offset=("offset_diff_h", "p_offset", 1), noise=("log_psi_ratio", "p_log_psi", 1))
MULT = (0.5, 1.0, 1.5)
PERM = 200
LEVELS = ("control", "case")


def cohort(seed: int):
    t, _ = simulate(WF, COMPS, n=120, window_h=(8, 18), seed=seed, depth=2e6, tau=TAU)
    t = genome(t, seed=seed + 1, tau=TAU)
    ids = sorted(set(t.resection))
    case = set(np.random.default_rng([seed, 5]).choice(ids, 60, replace=False))
    donors = pd.DataFrame({"status": ["case" if d in case else "control" for d in ids]}, index=ids)
    return t.rename(columns={"resection": "donor"}), donors


def detect(tab, null, k, axis, q95):
    col, pcol, sign = COLS[axis]
    est, p = float(tab.loc[k, col]), float(tab.loc[k, pcol])
    nd = null[col][k].to_numpy(float)
    if axis == "offset":
        est, nd = S.wrap(est), S.wrap(nd)
    z = est / np.nanstd(nd, ddof=1)
    return est, p, z, bool(p < 0.05 and abs(z) > (q95 if np.isfinite(q95) else 0) and np.sign(est) == sign)


def one(seed: int) -> list:
    warnings.simplefilter("ignore")
    t, donors = cohort(seed)
    res = cs.compass(t, donors=donors, groups="status", levels=LEVELS, anchors=ANCHORS, sampling="hospital hours",
                     mode="fast", seed=seed)
    comp = res.comparison
    ds = res.dataset
    case = donors.index[donors.status == "case"]
    rows = []

    def run(table, k, axis, m, size, mde, q95):
        d = cs.Dataset(table, anchors=ANCHORS, donors=donors, waveform=WF)
        c = d.contrast("status", levels=LEVELS, targets=[k], n_perm=PERM, n_boot=0, host_prior="arm",
                       permutation=C.PERMUTATION, seed=seed)
        est, p, z, hit = detect(c.table, c.null, k, axis, q95)
        rows.append(dict(seed=seed, target=k, axis=axis, m=m, size=size, mde=mde, q95=q95, est=est, p=p, z=z,
                         detected=hit))

    for k in TARGETS:
        for axis in COLS:
            mde, q95 = float(comp.loc[k, f"mde_{axis}"]), float(comp.loc[k, f"{axis}_gene_sets_z95"])
            run(t, k, axis, 0.0, 0.0, mde, q95)  # the null: no spike
            for m in MULT:
                size = COLS[axis][2] * m * mde
                arg = -size if axis == "coupling" else size  # spike takes the coupling drop (> 0)
                try:
                    table = power.spike(ds, k, case, axis, arg, np.random.default_rng([seed, 11, int(10 * m)]))
                except ValueError as e:  # e.g. a coupling drop beyond the target's coupling
                    rows.append(dict(seed=seed, target=k, axis=axis, m=m, size=size, mde=mde, q95=q95, error=str(e)))
                    continue
                run(table, k, axis, m, size, mde, q95)
    print(f"cohort {seed} done", flush=True)
    return rows


def sim(reps: int, jobs: int) -> None:
    from joblib import Parallel, delayed
    from clocksync.config import limit_threads
    limit_threads()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    rows = Parallel(n_jobs=jobs)(delayed(one)(s) for s in range(reps))
    pd.DataFrame([r for rr in rows for r in rr]).to_csv(OUT / "draws.csv", index=False)
    print(f"{reps} cohorts in {time.time() - t0:.0f} s", flush=True)


def score() -> None:
    d = pd.read_csv(OUT / "draws.csv")
    ok = d[d.get("error", pd.Series(np.nan, index=d.index)).isna()]
    rates = ok.groupby(["target", "axis", "m"]).agg(n=("detected", "size"), power=("detected", "mean"),
                                                    median_mde=("mde", "median"), median_size=("size", "median"),
                                                    median_est=("est", "median")).reset_index()
    rates["n_not_spiked"] = [int(((d.target == r.target) & (d.axis == r.axis) & (d.m == r.m)).sum()) - r.n
                             for r in rates.itertuples()]
    rates.to_csv(OUT / "rates.csv", index=False)
    print(rates.to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("sim", "score"), required=True)
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    sim(a.reps, a.jobs) if a.stage == "sim" else score()


if __name__ == "__main__":
    main()
