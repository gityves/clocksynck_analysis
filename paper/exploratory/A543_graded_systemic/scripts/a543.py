"""A543 (registered in `paper/docs/registered_experiments.md`): in T2D and obesity, do organ offsets scale with how
strongly each organ follows the feeding cue in mice?

Inputs (A235, A164 host): per-tissue case-minus-control offsets (`score_tissues.csv`, > 0 advanced) and the stored
within-matched-set permutation null and matched-set bootstrap draws (`draws/{null,boot}_<design>_<cohort>.npy`,
replicates x tissues x (d*, offset), columns in the plan order = the rows of `score_tissues.csv`).
Statistic: weighted least-squares slope beta of offset on the mouse feeding weight b_t over the weighted tissues
(weights 1 / null variance), Delta = beta x (b_liver - b_heart) [h]. Null: the same statistic on every null draw
(one-sided upper p); interval: +-1.645 x max(bootstrap SE, null SD) (A233 rule). Companions (score only): 50
expression-matched pseudo-clock sets (A235 `pseudo_clock`, same seed), Delta per set, clock-specific if above q95.

  --stage power   null SD of Delta per design and cohort, decidability of H543.2 (1.645 SD < 0.5 h). No observed slope.
  --stage score   H543.1-2, vent cohort, sensitivity weights, leave one tissue out, companions.

    python a543.py --stage power
    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A543_graded_systemic/scripts/a543.py --stage score --go
Controlled access: only aggregates are written.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
A235 = HERE.parents[2] / "A235_metabolic_offset"
OUT = HERE.parents[1] / "output"
B_FEED = {"Liver": 0.781, "Adipose - Subcutaneous": 0.652, "Adipose - Visceral (Omentum)": 0.447, "Lung": 0.371,
          "Kidney - Cortex": 0.278, "Heart - Left Ventricle": 0.233, "Heart - Atrial Appendage": 0.233}
B_SHIFT = {"Liver": 0.96, "Adipose - Subcutaneous": 0.88, "Adipose - Visceral (Omentum)": 0.04, "Lung": 0.16,
           "Kidney - Cortex": 0.21, "Heart - Left Ventricle": 0.13, "Heart - Atrial Appendage": 0.13}
SPAN = B_FEED["Liver"] - B_FEED["Heart - Left Ventricle"]          # 0.548
Z90, BOUND = 1.645, 0.5
DESIGNS, COHORTS = ("t2d", "obese"), ("fast", "vent")


def tissues(design, cohort):
    t = pd.read_csv(A235 / "output/score_tissues.csv")
    return t[(t.design == design) & (t.host == "A164") & (t.cohort == cohort)].reset_index(drop=True)


def draws(kind, design, cohort):
    return np.load(A235 / f"output/draws/{kind}_{design}_{cohort}.npy")[:, :, 1]


def delta(Y, b, w):
    """Delta [h] per row of Y (replicates x tissues), weighted LS slope on b times SPAN; NaN tissues dropped per row."""
    Y = np.atleast_2d(Y)
    ok = np.isfinite(Y)
    W = ok * w
    bm = (W * b).sum(1) / W.sum(1)
    ym = (W * np.where(ok, Y, 0)).sum(1) / W.sum(1)
    db = b[None, :] - bm[:, None]
    num = (W * db * (np.where(ok, Y, 0) - ym[:, None])).sum(1)
    return num / (W * db ** 2).sum(1) * SPAN


def setup(design, cohort, weights=B_FEED, drop=None):
    T = tissues(design, cohort)
    idx = [i for i, t in enumerate(T.tissue) if t in weights and t != drop]
    null, boot = draws("null", design, cohort)[:, idx], draws("boot", design, cohort)[:, idx]
    b = np.array([weights[t] for t in T.tissue.iloc[idx]])
    w = 1 / np.nanvar(null, axis=0, ddof=1)
    return T, idx, null, boot, b, w


def power():
    rows = []
    for d in DESIGNS:
        for c in COHORTS:
            T, idx, null, _, b, w = setup(d, c)
            sd = float(np.nanstd(delta(null, b, w), ddof=1))
            rows.append(dict(design=d, cohort=c, n_tissues=len(idx), tissues="; ".join(T.tissue.iloc[idx]),
                             null_sd_delta_h=sd, halfwidth90_h=Z90 * sd, mde80_h=2.49 * sd,
                             H543_2_decidable=bool(Z90 * sd < BOUND)))
    d = pd.DataFrame(rows)
    (OUT / "power").mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "power/power.csv", index=False)
    print(d.drop(columns="tissues").round(3).to_string(index=False))


def one(design, cohort, weights=B_FEED, drop=None):
    T, idx, null, boot, b, w = setup(design, cohort, weights, drop)
    y = T.offset_h.to_numpy(float)[idx]
    est = float(delta(y, b, w)[0])
    nd, bd = delta(null, b, w), delta(boot, b, w)
    nd, bd = nd[np.isfinite(nd)], bd[np.isfinite(bd)]
    se = max(float(np.std(bd, ddof=1)), float(np.std(nd, ddof=1)))
    return dict(design=design, cohort=cohort, n_tissues=len(idx), delta_h=est, null_sd_h=float(np.std(nd, ddof=1)),
                boot_se_h=float(np.std(bd, ddof=1)), lo90=est - Z90 * se, hi90=est + Z90 * se,
                p_upper=float((1 + np.sum(nd >= est)) / (1 + len(nd))),
                bounded_0_5h=bool(est - Z90 * se > -BOUND and est + Z90 * se < BOUND)), (T, idx, b, w)


def companions(design, jobs, n_pseudo=50, seed=0):
    """Delta of each pseudo-clock set in the fast cohort (A235 `pseudo_clock`, same seed as A235)."""
    sys.path.insert(0, str(A235 / "scripts"))
    import compute_a235 as K
    ML = K.ML
    cohorts = {"fast": ML.load_cohorts()["fast"]}
    plans, _, anchors, _, _, _ = ML.build(K.design_of(design), cohorts, tag="gtex_a235")
    T, idx, _, _, b, w = setup(design, "fast")
    if list(plans["fast"]) != list(T.tissue):
        raise RuntimeError("plan order differs from score_tissues.csv")
    ps = ML.pseudo_clock({"fast": plans["fast"]}, {"fast": anchors["fast"]}, n_pseudo, jobs, seed)
    return np.array([float(delta(p["fast"][idx], b, w)[0]) for p in ps])


def score(jobs):
    t0 = time.time()
    out = OUT / "score"
    out.mkdir(parents=True, exist_ok=True)
    main, sens = [], []
    for d in DESIGNS:
        for c in COHORTS:
            r, (T, idx, b, w) = one(d, c)
            main.append(r)
            for name, wt in (("shift_weights", B_SHIFT),):
                s, _ = one(d, c, wt)
                sens.append(dict(sensitivity=name, **s))
            for t in T.tissue.iloc[idx]:
                s, _ = one(d, c, drop=t)
                sens.append(dict(sensitivity=f"drop {t}", **s))
    M = pd.DataFrame(main)
    fast = M.cohort == "fast"
    p = M.loc[fast, "p_upper"].to_numpy()
    o = np.argsort(p)
    holm = np.empty_like(p)
    holm[o] = np.minimum(1, np.maximum.accumulate((len(p) - np.arange(len(p))) * p[o]))
    M.loc[fast, "p_holm"] = holm
    comp = []
    for d in DESIGNS:
        v = companions(d, jobs)
        q95 = float(np.quantile(v, 0.95))
        comp.append(dict(design=d, n_sets=len(v), sets_q95_h=q95, sets_median_h=float(np.median(v))))
        k = fast & (M.design == d)
        M.loc[k, "companion_q95_h"] = q95
        M.loc[k, "H543_1"] = bool((M.loc[k, "p_holm"] < 0.05).iloc[0] and (M.loc[k, "delta_h"] > q95).iloc[0])
        M.loc[k, "H543_2"] = bool(M.loc[k, "bounded_0_5h"].iloc[0])
        print(d, "companions done", f"{time.time() - t0:.0f} s", flush=True)
    M.to_csv(out / "main.csv", index=False)
    pd.DataFrame(sens).to_csv(out / "sensitivities.csv", index=False)
    pd.DataFrame(comp).to_csv(out / "companions.csv", index=False)
    print(M.round(3).to_string(index=False), "\n", pd.DataFrame(comp).round(3).to_string(index=False))
    print(f"runtime {time.time() - t0:.0f} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--go", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.stage == "score" and not a.go:
        sys.exit("score needs --go (after the dated power note)")
    power() if a.stage == "power" else score(a.jobs)


if __name__ == "__main__":
    main()
