"""A567, post hoc (label E): does a one-sided programme pass the pattern test (LR') without any clock?

Counts of the 14 clock genes for n samples. "clock": uniform phase, Rayleigh amplitude on the reference waveform. "one-sided":
one factor per sample that raises or lowers only the eight morning genes, by the same rms per gene as the clock, and no
clock. "nothing": gene noise only. All with a sample offset. Per data set: LR' (clocksync likelihood_test, both nulls) and
r_B with the true offset removed (what A567 measures).

    python one_sided_simulation.py        # output/one_sided_simulation.csv
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a567 as A  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

WF, GENES = A.WF, A.GENES
W = np.column_stack([np.asarray(WF.amp) * np.cos(WF.psi), np.asarray(WF.amp) * np.sin(WF.psi)])
MORNING = np.array([g in A.MORNING for g in GENES], float)


def one(kind, n, strength, seed):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([567, seed, n, int(100 * strength), ("clock", "one-sided", "nothing").index(kind)])
    clock = rng.normal(0, strength, (n, 2)) @ W.T
    rms = np.sqrt((strength ** 2 * (W[MORNING > 0] ** 2).sum(1)).mean())
    signal = {"clock": clock, "one-sided": rng.normal(0, rms, (n, 1)) * MORNING, "nothing": 0.0}[kind]
    offset, base = rng.normal(0, 0.15, (n, 1)), rng.uniform(np.log(2e-5), np.log(3e-4), 14)
    y = base + offset + signal + rng.normal(0, 0.25, (n, 14))
    depth = 3e6
    t = pd.DataFrame(rng.poisson(depth * np.exp(y)), columns=GENES).assign(donor=[f"d{i}" for i in range(n)], compartment="k", depth=depth, stratum="s")
    p = likelihood_test(t, WF, 500, np.random.default_rng(seed))["p"]
    q = np.log(np.maximum(t[GENES].to_numpy(float), 0.5) / depth) - offset
    return dict(kind=kind, n=n, strength=strength, seed=seed, p_LR=float(p), r_B=A.r_b(q - q.mean(0)))


def main():
    jobs = [(k, n, s, i) for k in ("clock", "one-sided", "nothing") for n in (32, 65) for s in (0.5, 1.0) for i in range(100)]
    d = pd.DataFrame(Parallel(6)(delayed(one)(*j) for j in jobs))
    d.to_csv(A.OUT / "one_sided_simulation.csv", index=False)
    print(d.groupby(["kind", "n", "strength"]).agg(called=("p_LR", lambda p: (p < 0.05).mean()), r_B=("r_B", "median")).round(3).to_string())


if __name__ == "__main__":
    main()
