"""A469: calibration of compass's per-compartment "detached" reading (clock-shaped between persons in stage 1, beyond
gene sets, with a coupling upper bound < 0.30). Simulated cohorts only; compass fast mode without groups (stages 1-3).

Cohort (H464.7 / A466): three stromal anchors, a T cell and the target "epithelial"; 08-18 h, depth 2e6, gene noise
0.35 for the clock and 1,500 non-clock genes, every clock x 2.5; n donors 20, 40, 70; seeds 0-29 per cell.

    RUN_CAP_GB=24 paper/common/run.sh a469.py --jobs 14
    python a469.py --smoke      (one cohort per cell at n 20, seeds 9000+)
Outputs: ../output/{calls.csv, rates.csv, summary.txt}
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper" / "exploratory" / "compass_2026-12-03" / "audit"))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
from common import genome  # noqa: E402

OUT = HERE.parent / "output"
WF = cs.gtex()
TAU, AMP = 0.35, 2.5
ANCHORS = ["fibroblast", "endothelial cell", "pericyte"]
EBOX = ["PER1", "PER2", "PER3", "NR1D1", "NR1D2", "DBP", "TEF", "CIART", "CRY2"]
RORE = ["ARNTL", "NPAS2", "CLOCK", "CRY1", "RORA"]
SCENARIOS = {  # target; must "detached" be avoided (gating) or is it the planted truth
    "detached_x1": (Compartment(1.0, 0.1, phase_sd_h=12), "power"),
    "detached_x05": (Compartment(0.5, 0.1, phase_sd_h=12), "power"),
    "partial_3h": (Compartment(1.0, 0.1, phase_sd_h=3), "gate"),
    "coupled": (Compartment(np.exp(0.2j), 0.1), "gate"),
    "weak_psi10": (Compartment(np.exp(0.2j), 1.0), "gate"),
    "no_clock": (Compartment(0.0, 0.0), "gate"),
    "regulator": (Compartment(0.0, 0.0), "limit"),
}
NS = (20, 40, 70)


def cohort(scenario, n, seed):
    comps = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05),
             "pericyte": Compartment(0.8, 0.08), "T cell": Compartment(0.6, 0.15),
             "epithelial": SCENARIOS[scenario][0]}
    t, _ = simulate(WF, comps, n=n, window_h=(8, 18), seed=seed, depth=2e6, tau=TAU, amplitude=AMP)
    t = genome(t, seed=seed + 10_000, tau=TAU).rename(columns={"resection": "donor"})
    if scenario == "regulator":  # one non-clock axis on the clock genes (E-box targets vs the ARNTL side), donor SD 0.5
        rng = np.random.default_rng([seed, 7])
        r = (t.compartment == "epithelial").to_numpy()
        genes = EBOX + RORE
        load = np.array([1.0 if g in EBOX else -1.0 for g in genes])
        X = t.loc[r, genes].to_numpy(float)
        t.loc[r, genes] = rng.poisson(X * np.exp(rng.normal(0, 0.5, r.sum())[:, None] * load[None, :]))
    return t


def one(scenario, n, seed):
    limit_threads(1)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = cs.compass(cohort(scenario, n, seed), anchors=ANCHORS, sampling="hospital hours", mode="fast",
                         seed=seed)
    x, p = res.reading.loc["epithelial"], res.pattern.loc["epithelial"]
    return dict(scenario=scenario, n=n, seed=seed, detached=bool(x.detached), coupling=x.coupling,
                coupling_hi=x.coupling_hi, C=p.C, p_C_adj=p.p_C_adj, pattern=p.pattern,
                beats_gene_sets=p.get("beats_gene_sets"), seconds=time.time() - t0)


def summary(r):
    out = ["A469 H469.1 ('detached' on the target; rule from the amendment)", ""]
    ok = True
    for _, x in r.iterrows():
        role = SCENARIOS[x.scenario][1]
        if role == "gate":
            hit = x.detached_rate <= 0.05
            ok &= hit
            out.append(f"  {x.scenario} n {x.n}: detached {x.detached_rate:.3f}: {'PASS' if hit else 'FAIL'}")
        else:
            out.append(f"  {x.scenario} n {x.n}: detached {x.detached_rate:.3f} ({role})")
    out.append(f"  H469.1: {'PASS' if ok else 'FAIL'}")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=14)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    s0, ns, out = 0, NS, OUT
    if a.smoke:
        a.reps, s0, ns, out = 1, 9000, (20,), OUT / "smoke"
    out.mkdir(parents=True, exist_ok=True)
    jobs = [(s, n, s0 + i) for s in SCENARIOS for n in ns for i in range(a.reps)]
    rows, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(one)(*j) for j in jobs)
    for i, res in enumerate(gen, 1):
        rows.append(res)
        print(f"[{time.time() - t0:6.0f}s] {i}/{len(jobs)} {res['scenario']} n {res['n']} seed {res['seed']} "
              f"{res['seconds']:.0f}s", flush=True)
        if i % 20 == 0:
            pd.DataFrame(rows).to_csv(out / "calls.csv", index=False)
    d = pd.DataFrame(rows).sort_values(["scenario", "n", "seed"])
    d.to_csv(out / "calls.csv", index=False)
    r = d.groupby(["scenario", "n"], sort=False).agg(
        detached_rate=("detached", "mean"), clock_shaped=("pattern", lambda v: (v == "clock-shaped").mean()),
        beats_sets=("beats_gene_sets", lambda v: v.astype(float).mean()), coupling_hi_median=("coupling_hi", "median"),
        reps=("seed", "size")).reset_index()
    r = r.set_index("scenario").loc[[s for s in SCENARIOS if s in set(r.scenario)]].reset_index()
    r.to_csv(out / "rates.csv", index=False)
    txt = summary(r)
    (out / "summary.txt").write_text(txt + "\n")
    print(r.round(3).to_string(index=False))
    print(txt)


if __name__ == "__main__":
    main()
