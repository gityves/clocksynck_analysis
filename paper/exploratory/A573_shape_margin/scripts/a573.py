"""A573: one margin for phase shifts: the false shift that normal differences of clock shape create.

    python a573.py margin                         noise-free, 28 peripheral GTEx tissues -> margin.csv
    python a573.py validate [--reps 400 --jobs 12]  planted pairs, verdict of the 90 % interval against the margin
    python a573.py real                           psoriasis, held out, atopic skin
Verdict: interval beyond the margin = desynchronised; within = in step; otherwise not decided. Positive = first tissue later.
"""
import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A571_shape_filter/scripts"))
import a571 as Z  # noqa: E402
from clocksync.paired import plane_projector  # noqa: E402

OUT = HERE.parent / "output"
HRS, GENES, NR = Z.HRS, Z.GENES, Z.NR
SETS = {"14": Z.WF, "core": Z.CORE}
WINDOWS = ((8, 18), (8, 16), (10, 16), (6, 20), (0, 24))
SHARE, N_BOOT = .2, 500
#        name                  shape   extra amplitude SD, NR1D1 [h], true shift [h]
CELLS = (("no difference", False, 0., 0., 0.), ("shape", True, 0., 0., 0.), ("shape, amplitude SD 0.25", True, .25, 0., 0.),
         ("shape, amplitude SD 0.5", True, .5, 0., 0.), ("shape, amplitude SD 0.75", True, .75, 0., 0.),
         ("shape, NR1D1 4 h", True, 0., 4., 0.), ("shape, shift 1 h", True, 0., 0., 1.), ("shape, shift 2 h", True, 0., 0., 2.),
         ("shape, shift 3 h", True, 0., 0., 3.))


def arrays(w):
    return np.asarray(w.amp, float), np.asarray(w.psi, float)


def false_shift(a, b, wf, window):
    """Shift [h] read between two tissues of shapes a, b (14 genes; no shift between them), sampled uniformly in a window."""
    i = [GENES.index(g) for g in wf.genes]
    (aa, pa), (ab, pb) = ((x[0][i], x[1][i]) for x in (a, b))
    t = np.linspace(*window, 241)[:-1] / HRS
    L = np.asarray(plane_projector(wf, None))
    z = [(q * np.cos(t[:, None] - p)) @ L.T for q, p in ((aa, pa), (ab, pb))]
    za, zb = ((v - v.mean(0)) @ np.array([1, 1j]) for v in z)
    return -np.angle(np.sum(za * np.conj(zb))) * HRS


def pair_shapes(a, b):
    """Shape a without its overall (amplitude-weighted) shift against b, on the 14 genes."""
    return (a[0], Z.no_common_shift(*a, *b)), b


def margin(out):
    T, rows = [arrays(w) for w in Z.tissue_shapes()], []
    for name, wf in SETS.items():
        for w in WINDOWS:
            def q(idx):
                v = np.abs([false_shift(*pair_shapes(T[i], T[j]), wf, w) for i, j in combinations(idx, 2)])
                return np.quantile(v, [.5, .95]), v.max()
            (med, q95), top = q(range(len(T)))
            rng = np.random.default_rng(573)
            half = [q(rng.permutation(len(T))[:len(T) // 2])[0][1] for _ in range(20)]
            rows.append(dict(genes=name, start=w[0], end=w[1], pairs=len(T) * (len(T) - 1) // 2, median=med, margin=q95, largest=top,
                             half_lo=min(half), half_hi=max(half)))
    m = pd.DataFrame(rows)
    m.to_csv(out / "margin.csv", index=False)
    print(m.round(2).to_string(index=False))


def read(y, margins, rng):
    """Per gene set: shift, 90 % patient bootstrap interval, verdict."""
    n, row = sum(len(v[0]) for v in y.values()), {}
    for name, wf in SETS.items():
        p = {k: Z.M.E.diff_pairs(*v, wf, wf) for k, v in y.items()}
        z = {k: len(v[0]) / n for k, v in p.items()}
        d = -np.angle(sum(z[k] * Z.M.A.ccorr_one(v) for k, v in p.items())) * HRS
        lo, hi = d + np.quantile(Z.M.wrap(-Z.M.A.boot_offset(p, z, rng, N_BOOT) - d), [.05, .95])
        m = margins[name]
        row |= {f"d_{name}": d, f"lo_{name}": lo, f"hi_{name}": hi,
                f"verdict_{name}": "desynchronised" if lo > m or hi < -m else "in step" if -m < lo and hi < m else "not decided"}
    return row


def one(P, T, cell, margins, seed):
    _, shape, sd, nr, shift = cell
    rng = np.random.default_rng(seed)
    b = a = (Z.AMP, Z.PSI)
    if shape:
        i, j = rng.choice(len(T), 2, replace=False)
        a, b = pair_shapes((T[i][0] * np.exp(rng.normal(0, sd, len(GENES))), T[i][1]), T[j])
    sign = rng.choice([-1, 1])
    if nr:
        p = a[1].copy()
        p[NR] += sign * nr / HRS
        a = a[0], p
    y = Z.plant(P, (a, b), SHARE, sign * shift, rng)
    return dict(sign=sign, **read(Z.M.as_frames(y), margins, rng))


def stored(out):
    m = pd.read_csv(out / "margin.csv", dtype={"genes": str})
    return m[(m.start == 8) & (m.end == 18)].set_index("genes").margin.to_dict()


def validate(reps, jobs, out):
    T, m, R = [arrays(w) for w in Z.tissue_shapes()], stored(out), []
    for d, which in enumerate(("psoriasis", "heldout")):
        P = Z.prepare(which)
        for c, cell in enumerate(CELLS):
            x = pd.DataFrame(Parallel(jobs, max_nbytes="1M")(delayed(one)(P, T, cell, m, [573, d, c, i]) for i in range(reps)))
            R.append(x.assign(design=which, cell=cell[0]))
            pd.concat(R).to_csv(out / "validate.csv", index=False)
            print(which, cell[0], "done", flush=True)
    S = [dict(design=d, cell=c, genes=g, read=(x[f"d_{g}"] * x.sign).median(), **{v: (x[f"verdict_{g}"] == v).mean() for v in ("desynchronised", "in step", "not decided")},
              wrong_sign=((x[f"verdict_{g}"] == "desynchronised") & (x[f"d_{g}"] * x.sign < 0)).mean())
         for (d, c), x in pd.concat(R).groupby(["design", "cell"], sort=False) for g in SETS]
    S = pd.DataFrame(S)
    S.to_csv(out / "validate_summary.csv", index=False)
    print("margins", m, "\n", S.round(3).to_string(index=False))


def real(out):
    m, rows = stored(out), []
    for i, which in enumerate(("psoriasis", "heldout", "atopic_dermatitis")):
        data = Z.M.load(which)
        rows.append(dict(set=which, pairs=sum(len(v[0]) for v in data.values()), **read(data, m, np.random.default_rng([573, 9, i]))))
    r = pd.DataFrame(rows)
    r.to_csv(out / "real.csv", index=False)
    print(r.round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["margin", "validate", "real"])
    ap.add_argument("--reps", type=int, default=400)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    Z.limit_threads(1)
    a.out.mkdir(parents=True, exist_ok=True)
    dict(margin=lambda: margin(a.out), validate=lambda: validate(a.reps, a.jobs, a.out), real=lambda: real(a.out))[a.stage]()
