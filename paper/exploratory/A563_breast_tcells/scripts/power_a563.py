"""A563, power: the first atlas (Kumar, A561) cut to the donors and clock-gene counts of the second (Reed). No pattern of the second is read.

For each class, replicates draw as many Kumar donors as Reed has with >= 20 cells (stratum kept), thin each to the clock-gene count of a random Reed
donor (never more than it has) and read LR'. Output: ../output/power.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[3]), str(HERE.parents[2] / "A561_lymphocyte_limit/scripts")]
import a561 as A  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402
from common.paths import DATA  # noqa: E402

REPS = 300


def one(kumar, counts, seed):
    limit_threads(1)
    warnings.simplefilter("ignore")
    rng = np.random.default_rng([563, seed])
    x = kumar.iloc[rng.choice(len(kumar), min(len(counts), len(kumar)), replace=False)].reset_index(drop=True)
    x = x[x.groupby("stratum").donor.transform("size") > 1].reset_index(drop=True)
    total = x[A.CLOCK].to_numpy(float).sum(1)
    keep = np.minimum(1, rng.choice(counts, len(x)) / np.maximum(total, 1))
    x[A.CLOCK] = rng.binomial(np.round(x[A.CLOCK].to_numpy(float)).astype(int), keep[:, None])
    x["depth"] = x.depth.to_numpy(float) * keep
    try:
        return likelihood_test(x, A.W, 200, rng)["p"] < 0.05
    except ValueError:
        return False


if __name__ == "__main__":
    reed = pd.read_parquet(DATA / "breast_hbca_cells/tcells.parquet").rename(columns={"BMAL1": "ARNTL"})
    reed = reed[["donor", "compartment", "n_cells", "depth", *A.CLOCK]]
    pb, _ = data.load("organ_breast")
    parts = {"CD4_T": ["breast:CD4_T"], "CD8_T": ["breast:CD8_T"], "T": ["breast:CD4_T", "breast:CD8_T"]}
    rows = []
    for kind, names in parts.items():
        r = reed[(reed.compartment == kind) & (reed.n_cells >= 20)]
        k = pb[pb.compartment.isin(names)].groupby(["donor", "stratum"])[[*A.CLOCK, "depth"]].sum().reset_index()
        counts = r[A.CLOCK].sum(axis=1).to_numpy(float)
        found = np.mean(Parallel(n_jobs=12)(delayed(one)(k, counts, i) for i in range(REPS)))
        rows.append(dict(kind=kind, donors=len(r), clock_counts=np.median(counts), kumar_donors=len(k),
                         kumar_clock_counts=k[A.CLOCK].sum(axis=1).median(), power=found))
    out = pd.DataFrame(rows)
    (HERE.parents[1] / "output").mkdir(exist_ok=True)
    out.to_csv(HERE.parents[1] / "output/power.csv", index=False)
    print(out.round(3).to_string())
