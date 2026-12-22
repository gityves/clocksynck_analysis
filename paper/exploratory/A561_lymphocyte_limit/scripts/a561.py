"""A561: how small a clock of tissue lymphocytes would the current pattern test (LR') find, relative to the fibroblasts of the same tissue?

Healthy donors of the A281 atlases. Pooled statistic of a class: the sum of LR' over its atlases, against the sums of the per-gene and of the
clock-shape null draws (p = the larger). Two insertions of a clock of r times the fibroblasts':
  strict  A326: the fibroblast rows of the shared donors, clock-plane states scaled by r, thinned to the lymphocytes' clock-gene counts
  own     the lymphocytes' own rows (their donors, depth and noise) plus r times the state of a random fibroblast row of the atlas, counting
          noise removed from the size of the states

    python a561.py check | power | score [--jobs 4]
Output (../output/): design.csv | power.csv, power_atlas.csv | score.csv, score_atlas.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from scipy.linalg import null_space  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync._core.pattern import _likelihood_ratio, _plane_in  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import projector, states  # noqa: E402
from clocksync.simulate import scale_clock  # noqa: E402
from common import cli, data  # noqa: E402

OUT = HERE.parents[1] / "output"
W, SEED, MIN_DONORS, REPS, N_NULL = cs.gtex(), 561, 15, 100, 200
CLOCK, SIZES = list(W.genes), (0.0, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.55, 0.70, 1.0)
FIBROBLASTS = {"lung_hlca": "lung:fibroblast", "heart_global": "heart:fibroblast", "organ_breast": "breast:fibroblast_stromal",
               "organ_colon": "colon:fibroblast_stromal", "organ_optic_nerve": "optic_nerve:nerve_fibroblast_stromal",
               "kong_ileum": "ileum:fibroblast_stromal", "kong_colon": "colon:fibroblast_stromal", "ibd_ileum": "ileum:stromal",
               "ibd_rectum": "rectum:stromal"}
T_CELLS = {"lung_hlca": "lung:T", "heart_global": "heart:lymphocyte", "organ_breast": "breast:CD4_T", "organ_colon": "colon:T_other",
           "organ_optic_nerve": "optic_nerve:nerve_T_other", "kong_ileum": "ileum:CD8_T", "kong_colon": "colon:CD4_T",
           "ibd_ileum": "ileum:T", "ibd_rectum": "rectum:T"}  # the pairs of A281


def load():
    """[(class, atlas, lymphocyte rows, fibroblast rows)] with >= 15 donors each."""
    out = []
    for name, stromal in FIBROBLASTS.items():
        pb, donors = data.load(name)
        if "healthy" in donors:
            pb = pb[pb.donor.isin(donors.index[donors.healthy.astype(bool)])]
        pb = pb[["donor", "compartment", "stratum", "depth", *CLOCK]].reset_index(drop=True)
        rows = {k: x.reset_index(drop=True) for k, x in pb.groupby("compartment")}
        organ = stromal.split(":")[0]
        for kind, k in (("T", T_CELLS[name]), ("B", f"{organ}:B"), ("plasma", f"{organ}:plasma")):
            if k in rows and min(len(rows[k]), len(rows[stromal])) >= MIN_DONORS:
                out.append((kind, name, rows[k], rows[stromal]))
    return out


def test(table, rng, n_null=N_NULL):
    """(LR', per-gene null draws, clock-shape null draws): `likelihood_test` with its draws."""
    x = np.log(np.maximum(table[CLOCK].to_numpy(float), 0.5) / table.depth.to_numpy(float)[:, None])
    strata = [np.asarray(i) for i in table.reset_index(drop=True).groupby("stratum").indices.values()]
    for rows in strata:
        x[rows] -= x[rows].mean(0)
    x -= x.mean(1, keepdims=True)
    freedom = len(x) - len(strata)
    basis = null_space(np.ones((1, x.shape[1])))
    whiten = np.linalg.inv(np.linalg.cholesky(basis.T @ np.diag((x**2).sum(0) / freedom) @ basis))

    def covariance(x):
        u = x @ basis @ whiten.T
        return u.T @ u / freedom

    plane, observed = _plane_in(W, basis, whiten), covariance(x)
    gene, shape = np.empty(n_null), np.empty(n_null)
    for i in range(n_null):
        z = x.copy()
        for rows in strata:
            z[rows] = np.take_along_axis(x[rows], np.argsort(rng.random(x[rows].shape), axis=0), axis=0)
        gene[i] = _likelihood_ratio(covariance(z), plane, freedom)
        shape[i] = _likelihood_ratio(observed, _plane_in(W.permuted(rng), basis, whiten), freedom)
    return float(_likelihood_ratio(observed, plane, freedom)), gene, shape


def pooled(results):
    """p of the sum over atlases."""
    observed = sum(r[0] for r in results)
    return max((1 + np.sum(sum(r[i] for r in results) >= observed)) / (1 + len(results[0][i])) for i in (1, 2))


def thin(table, target, rng):
    out, total = table.copy(), table[CLOCK].sum(axis=1).to_numpy(float)
    keep = np.minimum(1, target / np.maximum(total, 1))
    out[CLOCK] = rng.binomial(np.round(table[CLOCK].to_numpy(float)).astype(np.int64), keep[:, None])
    return out.assign(depth=table.depth.to_numpy(float) * keep)


def strict(lymphocytes, fibroblasts, r, rng):
    shared = set(lymphocytes.donor) & set(fibroblasts.donor)
    if len(shared) < MIN_DONORS:
        return None
    x = fibroblasts[fibroblasts.donor.isin(shared)].reset_index(drop=True)
    target = lymphocytes[lymphocytes.donor.isin(shared)][CLOCK].sum(axis=1).median()
    return thin(scale_clock(x, W, r, depth=x.depth.to_numpy(float), rng=rng), target, rng)


def own(lymphocytes, fibroblasts, r, rng):
    beta, noise = states(fibroblasts, projector(fibroblasts, W, counts=True), W, fibroblasts.depth.to_numpy(float))
    beta = np.array(beta)
    for rows in fibroblasts.groupby("stratum").indices.values():
        beta[rows] -= beta[rows].mean(0)
    total = (beta**2).sum(1).mean()
    clean = np.sqrt(max(0.0, 1 - np.trace(np.asarray(noise), axis1=-2, axis2=-1).mean() / total))
    state = r * clean * beta[rng.integers(len(beta), size=len(lymphocytes))]
    out = lymphocytes.copy()
    out[CLOCK] = lymphocytes[CLOCK].to_numpy(float) * np.exp(state @ W.X.T)
    return out


def replicate(kind, i, units, how, r, k):
    limit_threads(1)
    warnings.simplefilter("ignore")
    rows, results = [], []
    for j, (_, atlas, lymphocytes, fibroblasts) in enumerate(units):
        rng = np.random.default_rng([SEED, i, how == "own", int(100 * r), k, j])
        x = (own if how == "own" else strict)(lymphocytes, fibroblasts, r, rng)
        if x is None:
            continue
        results.append(test(x, rng))
        rows.append(dict(kind=kind, insertion=how, r=r, rep=k, atlas=atlas, p=pooled(results[-1:])))
    return rows + ([dict(kind=kind, insertion=how, r=r, rep=k, atlas="pooled", p=pooled(results))] if results else [])


def main():
    parser = cli.parser(__doc__)
    parser.add_argument("stage", choices=("check", "power", "score"))
    a = parser.parse_args()
    cli.setup(a)
    OUT.mkdir(parents=True, exist_ok=True)
    units = load()
    design = pd.DataFrame([dict(kind=kind, atlas=atlas, donors=len(l), fibroblast_donors=len(f), shared=len(set(l.donor) & set(f.donor)),
                                counts=l[CLOCK].sum(axis=1).median(), fibroblast_counts=f[CLOCK].sum(axis=1).median())
                           for kind, atlas, l, f in units])
    design.to_csv(OUT / "design.csv", index=False)
    print(design.to_string(), flush=True)
    classes = {kind: [u for u in units if u[0] == kind] for kind in ("T", "B", "plasma")}
    if a.stage == "check":  # the copy of the test equals the package's, on fibroblasts only
        from clocksync._core.pattern import likelihood_test
        for _, atlas, _, f in classes["T"]:
            print(atlas, round(test(f, np.random.default_rng(0), 50)[0], 4), round(likelihood_test(f, W, 0, None)["LR"], 4), flush=True)
    elif a.stage == "power":
        tasks = [delayed(replicate)(kind, i, u, how, r, k) for i, (kind, u) in enumerate(classes.items()) for how in ("strict", "own")
                 for r in SIZES for k in range(REPS)]
        rows = []
        for n, x in enumerate(Parallel(n_jobs=a.jobs, return_as="generator_unordered")(tasks), 1):
            rows += x
            if n % 200 == 0:
                print(n, len(tasks), flush=True)
        t = pd.DataFrame(rows)
        t["found"] = t.p < 0.05
        rates = t.groupby(["kind", "insertion", "atlas", "r"]).found.mean().unstack("r")
        rates[rates.index.get_level_values("atlas") == "pooled"].to_csv(OUT / "power.csv")
        rates.to_csv(OUT / "power_atlas.csv")
        print(rates.round(2).to_string())
    else:
        rows, single = [], []
        for i, (kind, u) in enumerate(classes.items()):
            results = [test(l, np.random.default_rng([SEED, 9, i, j]), 2000) for j, (_, _, l, _) in enumerate(u)]
            rows.append(dict(kind=kind, atlases=len(u), LR=sum(r[0] for r in results), p=pooled(results)))
            single += [dict(kind=kind, atlas=v[1], donors=len(v[2]), LR=r[0], p=pooled([r])) for v, r in zip(u, results)]
        pd.DataFrame(rows).to_csv(OUT / "score.csv", index=False)
        pd.DataFrame(single).to_csv(OUT / "score_atlas.csv", index=False)
        print(pd.DataFrame(rows).round(4).to_string(), "\n", pd.DataFrame(single).round(4).to_string())


if __name__ == "__main__":
    main()
