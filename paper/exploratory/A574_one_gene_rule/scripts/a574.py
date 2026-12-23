"""A574: the shape margin of A573 and one more condition: the shift stays beyond the margin whichever single gene is left out.

    python a574.py validate [--reps 400 --jobs 12]
    python a574.py real            after the validation
Verdict (14 genes): interval within the margin = in step; beyond it and every leave-one-gene-out estimate beyond it on the
same side = desynchronised; beyond it but not without gene g = one gene (g); otherwise not decided.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A573_shape_margin/scripts"))
import a573 as B  # noqa: E402

Z, HRS, GENES = B.Z, B.HRS, B.GENES
OUT = HERE.parent / "output"
WF = B.SETS["14"]
DROPS = {g: WF.drop([g]) for g in GENES}
MARGIN = B.stored(B.OUT)["14"]
#         name, extra amplitude SD, genes moved 4 h, true shift [h]
CELLS = [("shape", 0., (), 0.), ("shape, amplitude SD 0.25", .25, (), 0.), ("shift 1 h", 0., (), 1.), ("shift 2 h", 0., (), 2.),
         ("shift 3 h", 0., (), 3.), *((f"{g} alone", 0., (g,), 0.) for g in GENES), ("NR1D1 and NR1D2", 0., ("NR1D1", "NR1D2"), 0.)]


def estimate(y, wf):
    n = sum(len(v[0]) for v in y.values())
    p = {k: Z.M.E.diff_pairs(*v, wf, wf) for k, v in y.items()}
    w = {k: len(v[0]) / n for k, v in p.items()}
    return -np.angle(sum(w[k] * Z.M.A.ccorr_one(v) for k, v in p.items())) * HRS, p, w


def read(y, rng, every_drop=False):
    d, p, w = estimate(y, WF)
    lo, hi = d + np.quantile(Z.M.wrap(-Z.M.A.boot_offset(p, w, rng, B.N_BOOT) - d), [.05, .95])
    row, m = dict(d=d, lo=lo, hi=hi), MARGIN
    beyond = lo > m or hi < -m
    if beyond or every_drop:
        side = np.sign(d)
        without = {g: estimate(y, v)[0] for g, v in DROPS.items()}
        g = min(without, key=lambda k: side * without[k])
        row |= dict(weakest=g, without=without[g])
        if every_drop:
            row |= {f"without_{k}": v for k, v in without.items()}
        verdict = "desynchronised" if side * without[g] > m else "one gene"
    if not beyond:
        verdict = "in step" if -m < lo and hi < m else "not decided"
    return row | dict(verdict=verdict)


def one(P, T, cell, seed):
    _, sd, moved, shift = cell
    rng = np.random.default_rng(seed)
    i, j = rng.choice(len(T), 2, replace=False)
    a, b = B.pair_shapes((T[i][0] * np.exp(rng.normal(0, sd, len(GENES))), T[i][1]), T[j])
    sign = rng.choice([-1, 1])
    psi = a[1].copy()
    for g in moved:
        psi[GENES.index(g)] += sign * 4 / HRS
    return dict(sign=sign, **read(Z.M.as_frames(Z.plant(P, ((a[0], psi), b), B.SHARE, sign * shift, rng)), rng))


def validate(reps, jobs, out):
    T, R = [B.arrays(w) for w in Z.tissue_shapes()], []
    for d, which in enumerate(("psoriasis", "heldout")):
        P = Z.prepare(which)
        for c, cell in enumerate(CELLS):
            x = pd.DataFrame(Parallel(jobs, max_nbytes="1M")(delayed(one)(P, T, cell, [574, d, c, i]) for i in range(reps)))
            R.append(x.assign(design=which, cell=cell[0]))
            pd.concat(R).to_csv(out / "validate.csv", index=False)
            print(which, cell[0], "done", flush=True)
    S = [dict(design=d, cell=c, read=(x.d * x.sign).median(), **{v: (x.verdict == v).mean() for v in ("desynchronised", "one gene", "in step", "not decided")})
         for (d, c), x in pd.concat(R).groupby(["design", "cell"], sort=False)]
    S = pd.DataFrame(S)
    S.to_csv(out / "validate_summary.csv", index=False)
    print(S.round(3).to_string(index=False))


def real(out):
    r = pd.DataFrame([dict(set=w, **read(Z.M.load(w), np.random.default_rng([574, 9, i]), True))
                      for i, w in enumerate(("psoriasis", "heldout", "atopic_dermatitis"))])
    r.to_csv(out / "real.csv", index=False)
    print("margin", round(MARGIN, 3), "\n", r.round(2).T.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["validate", "real"])
    ap.add_argument("--reps", type=int, default=400)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    Z.limit_threads(1)
    a.out.mkdir(parents=True, exist_ok=True)
    validate(a.reps, a.jobs, a.out) if a.stage == "validate" else real(a.out)
