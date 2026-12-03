"""A462: is the brain-late gap between clocksync and the timed truth (A459 benchmark) a donor-subset artefact of the truth?

    a462.py --stage check | score

Two arms with identical code: ALL (every fast death) and SUB (fast deaths with >= 1 brain-region sample). In each arm
the timed truth (`model_truth`, global waveform) and the clocksync draws (benchmark fit: every tissue an anchor,
cross-fitted waveform) use that arm's donors only; n 40, designs full and window, 10 draws. Per draw S = mean centred
offset error (clocksync minus truth) over brain regions minus over the other tissues; D = S_ALL - S_SUB with a
draw-bootstrap 90 % interval. `check`: the S statistic on a toy table with a planted gap (no data read).
Outputs (aggregates only): output/{draws,summary}.csv.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
sys.path.insert(0, str(ROOT / "paper/results/figure_1/scripts/method"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import cli  # noqa: E402
from common.benchmark import evaluate as ev  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

OUT = HERE.parent / "output"
N, DRAWS, N_BOOT = 40, 10, 2000


def gap(err: pd.Series) -> float:
    """Mean offset error of brain regions minus that of the other tissues (h)."""
    brain = err.index.str.startswith("Brain")
    return float(err[brain].mean() - err[~brain].mean())


def errors(est: pd.DataFrame, truth: pd.DataFrame) -> pd.Series:
    k = est.index.intersection(truth.index)
    e, t = ev.centred(est, k), ev.centred(truth, k)
    return pd.Series(ev.wrap(e.offset_h - t.offset_h), index=k)


def check():
    rng = np.random.default_rng(0)
    tissues = [f"Brain - r{i}" for i in range(13)] + [f"T{i}" for i in range(27)]
    truth = pd.DataFrame({"amplitude": 1.0, "offset_h": rng.uniform(-6, 6, 40)}, index=tissues)
    est = truth.copy()
    est.loc[est.index.str.startswith("Brain"), "offset_h"] += 0.6
    s = gap(errors(est, truth))
    assert abs(s - 0.6) < 1e-9, s
    assert abs(gap(errors(truth, truth))) < 1e-12
    print(f"check passed: planted gap 0.6 h read as {s:.3f} h")


def score():
    import compute_gtex_benchmark as B
    import clocksync as cs

    OUT.mkdir(parents=True, exist_ok=True)
    tissues = B.working_hours_tissues()
    data = B.load(tissues)
    table = B.clock_table(data)
    tod = B.donor_times(data)
    sub = set(table.donor[table.compartment.str.startswith("Brain")])
    rows = []
    for arm, keep in (("ALL", set(tod.index)), ("SUB", sub)):
        t_arm = table[table.donor.isin(keep)]
        truth = B.model_truth(t_arm, cs.gtex(), tod)
        arm_tod = tod.loc[sorted(keep)]
        for design in ("full", "window"):
            pool = arm_tod.index[in_window(arm_tod)] if design == "window" else arm_tod.index
            rng = np.random.default_rng([462, design == "window"])  # same draws' generator in both arms
            for i in range(DRAWS):
                t0 = time.time()
                donors = np.sort(rng.choice(pool, min(N, len(pool)), replace=False))
                est = B.clocksync_estimates(B.clock_table(data, donors)[lambda d: d.donor.isin(keep)],
                                            B.cross_fit_waveform(t_arm, donors), 0)
                rows.append(dict(arm=arm, design=design, draw=i, n_pool=len(pool), S=gap(errors(est, truth))))
                print(arm, design, i, f"{time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "draws.csv", index=False)
    rng = np.random.default_rng([462, 9])
    summ = []
    for design, g in d.groupby("design"):
        a = g[g.arm == "ALL"].S.to_numpy()
        s = g[g.arm == "SUB"].S.to_numpy()
        boot = [rng.choice(a, len(a)).mean() - rng.choice(s, len(s)).mean() for _ in range(N_BOOT)]
        D = a.mean() - s.mean()
        summ.append(dict(design=design, S_ALL=a.mean(), S_SUB=s.mean(), D=D, D_lo=np.quantile(boot, 0.05),
                         D_hi=np.quantile(boot, 0.95), n_pool_SUB=int(g[g.arm == "SUB"].n_pool.iloc[0]),
                         n_pool_ALL=int(g[g.arm == "ALL"].n_pool.iloc[0]),
                         verdict="subset artefact" if abs(s.mean()) < 0.2 and D > 0.3 and np.quantile(boot, 0.05) > 0
                         else "brain-specific" if s.mean() >= 0.4 else "not decided"))
    summ = pd.DataFrame(summ)
    summ.to_csv(OUT / "summary.csv", index=False)
    print(summ.round(3).to_string(index=False))


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=("check", "score"), required=True)
    args = ap.parse_args()
    cli.setup(args)
    check() if args.stage == "check" else score()


if __name__ == "__main__":
    main()
