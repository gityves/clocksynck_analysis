"""A501: stage-1 likelihood ratio with each sample's common offset removed before the null is built, in simulation.

LR'  as the A500 LR, but log fractions are first centred per sample across genes, so the whitening variances and
     both permutation nulls no longer carry the per-sample offset (the A500 per-gene permutation turned a shared
     offset into independent per-gene noise). The observed statistic is unchanged.
LR   the A500 statistic, recomputed on the same data sets (paired control).
C    `clocksync.stages.coherence_test`.
Scenarios, sizes and replicates as A500; seed 501.

  run      every cell (scenario x n) x replicates   -> output/replicates.csv
  summary  rates and H501.1-4                        -> output/rates.csv, output/tests.csv
"""
from __future__ import annotations

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from clocksync import stages as G
from clocksync.config import limit_threads
from clocksync.waveform import gtex

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "exploratory" / "A500_pattern_likelihood" / "scripts"))
from common.cli import parser  # noqa: E402
from a500 import NS, SCENARIOS, draw, log_fractions, lr_test  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "output"
ALPHA = 0.05


def one(task) -> dict:
    scen, n, rep, n_perm, seed = task
    rng = np.random.default_rng([seed, list(SCENARIOS).index(scen), n, rep])
    wf = gtex()
    t = draw(wf, scen, n, rng)
    c, p_c, _ = G.coherence_test(t, wf, n_perm, rng)
    x, q = log_fractions(t, wf.genes)
    old = lr_test(x, q, wf, n_perm, rng)
    new = lr_test(x - x.mean(1, keepdims=True), q, wf, n_perm, rng)
    return dict(scenario=scen, n=n, rep=rep, C=c, p_C=p_c,
                lr=old["lr"], p_gene=old["p_gene"], p_shape=old["p_shape"],
                lr2=new["lr"], p2_gene=new["p_gene"], p2_shape=new["p_shape"])


def run(n_rep: int, n_perm: int, seed: int, jobs: int, out: Path) -> None:
    tasks = [(s, n, r, n_perm, seed) for s in SCENARIOS for n in NS for r in range(n_rep)]
    rows, t0 = [], time.time()
    with Pool(jobs, initializer=limit_threads, initargs=(1,)) as pool:
        for i, row in enumerate(pool.imap_unordered(one, tasks, chunksize=4)):
            rows.append(row)
            if (i + 1) % 200 == 0 or i + 1 == len(tasks):
                print(f"{i + 1}/{len(tasks)} replicates, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(out / "replicates.csv", index=False)


def summary(out: Path) -> None:
    d = pd.read_csv(out / "replicates.csv")
    d["call_C"] = d.p_C < ALPHA
    d["call_LR"] = (d.p_gene < ALPHA) & (d.p_shape < ALPHA)
    d["call_LR2"] = (d.p2_gene < ALPHA) & (d.p2_shape < ALPHA)
    d["call_LR2_gene"] = d.p2_gene < ALPHA
    calls = ["call_C", "call_LR", "call_LR2", "call_LR2_gene"]
    rows = []
    for (s, n), g in d.groupby(["scenario", "n"]):
        r = dict(scenario=s, n=n, reps=len(g))
        for c in calls:
            k = int(g[c].sum())
            ci = binomtest(k, len(g)).proportion_ci()
            r.update({c: k / len(g), f"{c}_lo": ci.low, f"{c}_hi": ci.high})
        rows.append(r)
    rates = pd.DataFrame(rows)
    rates.to_csv(out / "rates.csv", index=False)
    calib = rates[rates.scenario.str.match(r"N[12]")]
    spec = rates[rates.scenario.isin(["N3", "N4"])]
    power = rates[rates.scenario.str.startswith("A")]
    diff = power.call_LR2 - power.call_C
    sign_p = (binomtest(int((diff > 0).sum()), int((diff != 0).sum()), alternative="greater").pvalue
              if (diff != 0).any() else 1.0)
    a3 = d[d.scenario == "A3"]
    gain, loss = int((a3.call_LR2 & ~a3.call_LR).sum()), int((a3.call_LR & ~a3.call_LR2).sum())
    mcn_p = binomtest(gain, gain + loss, alternative="greater").pvalue if gain + loss else 1.0
    tests = pd.DataFrame([
        dict(test="H501.1", stat="LR'", value=calib.call_LR2.max(), passes=bool(calib.call_LR2.max() <= 0.08)),
        dict(test="H501.2", stat="LR' - C", value=(spec.call_LR2 - spec.call_C).max(),
             passes=bool((spec.call_LR2 - spec.call_C).max() <= 0.05)),
        dict(test="H501.3", stat="LR' - C", value=diff.mean(), passes=bool(diff.mean() > 0 and sign_p < ALPHA),
             p=sign_p),
        dict(test="H501.4", stat="A3 LR' only - LR only", value=gain - loss,
             passes=bool(gain > loss and mcn_p < ALPHA), p=mcn_p),
    ])
    tests.to_csv(out / "tests.csv", index=False)
    print(rates[["scenario", "n"] + calls].round(3).to_string(index=False))
    print(tests.to_string(index=False))


if __name__ == "__main__":
    ap = parser(__doc__)
    ap.add_argument("stage", choices=["run", "summary"])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--perm", type=int, default=1000)
    a = ap.parse_args()
    seed = 501 + a.seed
    out = OUT if a.subsample is None else OUT / "subsample"
    out.mkdir(parents=True, exist_ok=True)
    if a.stage == "run":
        reps, perm = (a.subsample, 50) if a.subsample is not None else (a.reps, a.perm)
        run(reps, perm, seed, a.jobs, out)
    summary(out)
