"""A577, descriptive: LR' alone in the 63 baboon organs (12 animals each: too few for the arms test).
Output: output/baboon_lr.csv."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np, pandas as pd  # noqa: E402,E401
from joblib import Parallel, delayed  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from common.paths import DATA  # noqa: E402


def read(i, k, t):
    r = likelihood_test(t.reset_index(drop=True), cs.gtex(), 999, np.random.default_rng([1, i]))
    return dict(organ=k, n=len(t), p_gene=r["p_gene"], p_shape=r["p_shape"], p=r["p"])


if __name__ == "__main__":
    pb = pd.read_parquet(DATA / "derived/A263/baboon_genomewide.parquet")
    d = pd.DataFrame(Parallel(8)(delayed(read)(i, k, t) for i, (k, t) in enumerate(pb.groupby("compartment"))))
    d.to_csv(HERE.parents[1] / "output/baboon_lr.csv", index=False)
    print((d.p < .05).sum(), len(d))
