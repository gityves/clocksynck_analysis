"""A464 H464.4, stage 1 (no gene sets): do per-arm gene-noise weights remove the leak of unequal gene noise or depth?

Design as `audit/check_noise_arms.py`: three stromal anchors and seven organs (check_window.BASE), 60 + 60 donors, both
arms sampled 08-18 h, no clock change. Scenarios (control / case gene-level noise SD, control / case depth):
    same020       0.20 / 0.20, 2e6 / 2e6   (null; also the check that per-arm projectors change nothing)
    noisier_case  0.20 / 0.35, 2e6 / 2e6
    shallow_case  0.20 / 0.20, 2e6 / 2e5
Only the clock genes are simulated (`with_genome=False`; the arms are simulated one at a time, so each carries its own
`tau` and depth, exactly as `common.arms` does); the non-clock genome of the audit is not used, so the per-arm
weights see the gene noise of the clock genes only. Each cohort is read twice on the same permutations seed: fixed
weights (`Dataset(...)`) and per-arm weights (`Dataset(..., weight_by=arm)`); `C._contrast` (aligned permutations, arm
prior) and `C._classify` without gene sets (raw calls). Readings: the seven organs.

    python h464_4_arm_weights.py --reps 30 --perm 500 --jobs 4   ->  output/h464_4/{draws.csv, rates.csv, summary.txt}
    python h464_4_arm_weights.py --smoke
"""

import argparse
import importlib
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "h464_4"
sys.path[:0] = [str(HERE.parents[1] / "compass_2026-12-03" / "audit")]

from check_window import BASE  # noqa: E402
from common import ANCHORS, arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402

C = importlib.import_module("clocksync.compass")
LEVELS = ("control", "case")
SCEN = {"same020": ((0.20, 0.20), (2e6, 2e6)), "noisier_case": ((0.20, 0.35), (2e6, 2e6)),
        "shallow_case": ((0.20, 0.20), (2e6, 2e5))}
ORGANS = [k for k in BASE if k not in ANCHORS]
PCOL = dict(coupling="p_star", volume="p_log_z2", noise="p_log_psi", offset="p_offset")
ECOL = dict(coupling="d_star", volume="log_z2_ratio", noise="log_psi_ratio", offset="offset_diff_h")
AXES = ("noise", "volume", "coupling", "offset")  # noise = psi


def cohort(scen, seed):
    (tau0, tau1), (dep0, dep1) = SCEN[scen]
    parts, dons = [], []
    for lab, tau, dep, s in ((LEVELS[0], tau0, dep0, seed), (LEVELS[1], tau1, dep1, seed + 500)):
        t, d = arms(BASE, None, n=(60,), windows=((8, 18),), seed=s, tau=tau, depth=dep, labels=(lab,),
                    with_genome=False)
        parts.append(t)
        dons.append(d)
    return pd.concat(parts, ignore_index=True), pd.concat(dons)


def one(scen, seed, perm):
    limit_threads(1)
    t, d = cohort(scen, seed)
    lab = d.status
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for w in ("fixed", "per_arm"):
            ds = Dataset(t, anchors=list(ANCHORS), donors=d, weight_by=lab if w == "per_arm" else None)
            c = C._contrast(ds, lab, LEVELS, ds.compartments, [], perm, 0, seed)
            if c.observed is None:
                rows.append(dict(scenario=scen, seed=seed, weights=w, organ="", gate="arm gate failed"))
                continue
            tab = C._classify(c, [], C.MARGINS, LEVELS, None, False, set())
            for k in ORGANS:
                if k not in c.table.index or k not in tab.index:
                    continue
                r = dict(scenario=scen, seed=seed, weights=w, organ=k, gate="ok")
                for a in AXES:
                    r[f"p_{a}"] = float(c.table.loc[k, PCOL[a]])
                    r[f"est_{a}"] = float(c.table.loc[k, ECOL[a]])
                    r[f"call_{a}"] = str(tab.loc[k, f"call_{a}"])
                rows.append(r)
    return rows


def evaluate(d):
    d = d[d.gate == "ok"]
    rows = []
    for (sc, w), x in d.groupby(["scenario", "weights"]):
        r = dict(scenario=sc, weights=w, n_readings=len(x), n_cohorts=x.seed.nunique())
        for a in AXES:
            r[f"p05_{a}"] = float((x[f"p_{a}"] < 0.05).mean())
        r["quieter"] = float((x.call_volume == "down").mean())
        r["call_any_noise"] = float(x.call_noise.isin(["up", "down"]).mean())
        rows.append(r)
    rt = pd.DataFrame(rows)
    num = [c for c in rt if c.startswith("p05_") or c in ("quieter", "call_any_noise")]
    diff = rt[rt.weights == "per_arm"].set_index("scenario")[num] - rt[rt.weights == "fixed"].set_index("scenario")[num]
    diff = diff.add_prefix("diff_").reset_index().assign(weights="per_arm - fixed")
    return pd.concat([rt, diff], ignore_index=True)


def summary(rt):
    g = lambda s, w, c: float(rt[(rt.scenario == s) & (rt.weights == w)][c].iloc[0])  # noqa: E731
    L = ["H464.4 stage 1 (no gene sets), evaluated on rates.csv", ""]
    p = g("noisier_case", "per_arm", "p05_noise")
    q = g("noisier_case", "per_arm", "quieter")
    L.append(f"(a) {'PASS' if p <= 0.20 else 'FAIL'}: psi raw p < 0.05 at 0.20 / 0.35 with per-arm weights {p:.3f} "
             f"(rule <= 0.20; fixed weights {g('noisier_case', 'fixed', 'p05_noise'):.3f}; audit 0.77).")
    L.append(f"    'quieter' at 0.20 / 0.35: per-arm {q:.3f} (rule <= 0.01, 1 of 100; fixed "
             f"{g('noisier_case', 'fixed', 'quieter'):.3f}): {'PASS' if q <= 0.01 else 'FAIL'}.")
    p = g("shallow_case", "per_arm", "p05_noise")
    L.append(f"(b) {'PASS' if p <= 0.15 else 'FAIL'}: psi raw p < 0.05 at depth 2e6 / 2e5 with per-arm weights {p:.3f} "
             f"(rule <= 0.15; fixed {g('shallow_case', 'fixed', 'p05_noise'):.3f}; audit 0.25). Readable gene sets "
             "not applied at this stage; all cohorts counted.")
    cols = [c for c in rt if c.startswith("p05_") or c in ("quieter",)]
    dd = {c: abs(g("same020", "per_arm", c) - g("same020", "fixed", c)) for c in cols}
    ok = all(v <= 0.02 for v in dd.values())
    L.append(f"(c) {'PASS' if ok else 'FAIL'}: null check at equal noise (0.20 / 0.20), every rate within 0.02 of fixed "
             "weights: " + "; ".join(f"{c} {v:.3f}" for c, v in dd.items()))
    L += ["", "Gene-set part (a with sets, b counted on readable sets) not run at this stage."]
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--perm", type=int, default=500)
    ap.add_argument("--smoke", action="store_true", help="one cohort per cell, 50 permutations, to a smoke folder")
    ap.add_argument("--scen", nargs="*", default=list(SCEN))
    a = ap.parse_args()
    if a.smoke:
        a.reps, a.perm = 1, 50
    out = OUT / "smoke" if a.smoke else OUT
    out.mkdir(parents=True, exist_ok=True)
    cells = [(s, r) for s in a.scen for r in range(a.reps)]
    rows, n = [], 0
    for i in range(0, len(cells), 20):  # partial results every 20 cohorts
        for r in Parallel(n_jobs=a.jobs, return_as="generator")(delayed(one)(s, r, a.perm) for s, r in cells[i:i + 20]):
            rows += r
            n += 1
            print(f"done {n}/{len(cells)} {r[0]['scenario']} seed={r[0]['seed']}", flush=True)
        pd.DataFrame(rows).to_csv(out / "draws.csv", index=False)
    rt = evaluate(pd.DataFrame(rows))
    rt.to_csv(out / "rates.csv", index=False)
    txt = summary(rt) if set(SCEN) <= set(rt.scenario) else "(partial scenario set: pass rules not evaluated)"
    (out / "summary.txt").write_text(txt + "\n")
    print(rt.to_string(index=False))
    print(txt)


if __name__ == "__main__":
    main()
