"""A558, H558.4: is the detached clock of oesophageal cancer cells a mixture of tumour types that share one baseline?

No patient label is deposited, so tumours are grouped by the expression of their cancer cells (genome without clock genes, the broad responsive
genes and lowly expressed genes; residuals within stratum; first 5 principal components; k-means, k = 2 and 3). Every group then has its own
baseline in every compartment, and the A513 call is read again with its registered options.

    PYTHONPATH=~/.cache/a558/after/src python a558_esca.py --reading original | k2 | k3 | random1 ... random5 [--jobs 4]
    PYTHONPATH=~/.cache/a558/after/src python a558_esca.py --reading simulation

Outputs: output/esca/<reading>/ (`Compass.to_dir`), output/esca/simulation.csv.
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT, EXPLORATORY = HERE.parent / "output/esca", HERE.parents[1]
sys.path.insert(0, str(EXPLORATORY / "A513_cancer_classes/scripts"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync._core.responsive_broad import RESPONSIVE_BROAD  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

TARGET = "tumour:epi_high"
META = ("donor", "compartment", "stratum", "n_cells", "depth")
MIN_GROUP = 5  # a smaller expression group joins its nearest neighbour


def tumour_groups(table: pd.DataFrame, k: int) -> pd.Series:
    """donor -> expression group of its cancer cells; donors without them: "none"."""
    from scipy.cluster.vq import kmeans2
    cells = table[table.compartment == TARGET].set_index("donor")
    genes = [g for g in cells if g not in META and pd.api.types.is_numeric_dtype(cells[g])]
    genes = [g for g in genes if g not in set(cs.gtex().genes) | set(RESPONSIVE_BROAD) and cells[g].mean() >= 10]
    y = np.log((cells[genes] + 0.5).div(cells.depth, axis=0))
    y = y - y.groupby(cells.stratum).transform("mean")
    y = y[y.std().nlargest(2000).index]
    u, s, _ = np.linalg.svd((y - y.mean()).to_numpy(), full_matrices=False)
    points = u[:, :5] * s[:5]
    best = min((kmeans2(points, k, minit="++", seed=seed, iter=100) for seed in range(50)),
               key=lambda fit: ((points - fit[0][fit[1]])**2).sum())
    centres, group = best[0], best[1].copy()
    for small in [g for g in range(k) if 0 < (group == g).sum() < MIN_GROUP]:
        others = [g for g in range(k) if g != small and (group == g).sum() >= MIN_GROUP]
        group[group == small] = min(others, key=lambda g: ((centres[g] - centres[small])**2).sum())
    return pd.Series([f"g{g}" for g in group], index=cells.index)


def read(reading: str, jobs: int) -> None:
    import a513
    table = a513.table("ESCA", a513.split_high())
    groups = None
    if reading.startswith("k"):
        groups = tumour_groups(table, int(reading[1:]))
    elif reading.startswith("random"):  # as many tumours per group as k2, drawn at random
        groups = tumour_groups(table, 2)
        groups = pd.Series(np.random.default_rng([558, int(reading[6:])]).permutation(groups.to_numpy()), index=groups.index)
    if groups is not None:
        table["stratum"] = table.stratum.astype(str) + "|" + table.donor.map(groups).fillna("none")
        print(reading, "tumours per group", groups.value_counts().to_dict(), flush=True)
    result = cs.compass(table, donor="donor", compartment="compartment", stratum="stratum", anchors=a513.anchors_of(table),
                        sampling="hospital hours", mode="paper", n_jobs=jobs, seed=0, out_dir=OUT / reading)
    print(result, flush=True)


def _simulated(shift: float, coupled: bool, seed: int) -> dict:
    limit_threads(1)
    warnings.simplefilter("ignore")
    n, rng = 65, np.random.default_rng([seed, int(100 * shift), coupled])
    amplitude = {"fibroblast": 0.9, "endothelial": 0.9, "mural": 0.9, "cancer": 0.75}
    parts = cs.simulate(cs.gtex(), {k: cs.Compartment(a, psi=0.12, coupled=coupled or k != "cancer") for k, a in amplitude.items()}, n=n,
                        window_h=(8, 18), seed=int(rng.integers(1 << 31)), depth=1e6)[0]
    genes, second = list(cs.gtex().genes), rng.random(n) < 0.5
    rows = (parts.compartment == "cancer") & parts.donor.map(dict(zip(sorted(set(parts.donor)), second)))
    parts.loc[rows, genes] = np.round(parts.loc[rows, genes] * np.exp(rng.normal(0, shift, len(genes))))
    out = {}
    for name in ("one baseline", "own baselines"):
        t = parts if name == "one baseline" else parts.assign(stratum=parts.donor.map(dict(zip(sorted(set(parts.donor)), second.astype(str)))))
        fit = cs.Dataset(t, anchors=["fibroblast", "endothelial", "mural"]).fit(n_boot=60, gate=False, seed=0).table.loc["cancer"]
        out |= {f"c, {name}": fit.coupling, f"below 0.30, {name}": fit.coupling_hi < 0.30}
    return dict(shift=shift, coupled=coupled, **out)


def simulation(jobs: int) -> None:
    from joblib import Parallel, delayed
    tasks = [(shift, coupled, seed) for shift in (0, 0.3, 0.6, 1.0) for coupled in (True, False) for seed in range(60)]
    table = pd.DataFrame(Parallel(n_jobs=jobs)(delayed(_simulated)(*task) for task in tasks))
    OUT.mkdir(parents=True, exist_ok=True)
    table.groupby(["coupled", "shift"]).mean().to_csv(OUT / "simulation.csv")
    print(table.groupby(["coupled", "shift"]).mean().round(2).to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reading", required=True)
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    warnings.simplefilter("ignore")
    limit_threads(1)
    simulation(a.jobs) if a.reading == "simulation" else read(a.reading, a.jobs)
