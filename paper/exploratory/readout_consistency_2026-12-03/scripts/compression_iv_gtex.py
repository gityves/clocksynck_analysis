"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03). Is the apparent compression of untimed GTEx offsets real, or regression
dilution from the noise of the timed truth? Untimed offsets (paper's peripheral host, all donors of the design) against
timed offsets from two independent donor halves: kappa = cov(u, t_B) / cov(t_A, t_B) (1: no compression), and the naive
slope of u - t on t (as `host_blocks_gtex.py`) for comparison; brain-minus-other gap with each half's truth.

    compression_iv_gtex.py [--n-split 200]    -> output/compression_iv.csv (aggregates only)
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from nonclock_adjust_gtex import OUT, timed_truth  # noqa: E402  (sets the paper paths)
from common import cli  # noqa: E402
from common.benchmark import evaluate as ev  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402


def centred_offsets(est, k):
    return ev.centred(est, k).offset_h


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--n-split", type=int, default=200)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B
    import clocksync as cs

    wf = cs.gtex()
    data = B.load(B.working_hours_tissues())
    table = B.clock_table(data)
    tod = B.donor_times(data)
    tissues = sorted(table.compartment.unique())
    per = [t for t in tissues if not t.startswith("Brain -") and t != "Pituitary"]
    rng = np.random.default_rng(4632)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d_all = cs.Dataset(table.drop(columns="tod"), anchors=per, waveform=wf).data  # states of every fast death
    rows = []
    for design, truth_pool in (("full", "full"), ("window", "full"), ("window", "window")):
        keep = tod.index[in_window(tod)] if design == "window" else tod.index
        tab = table[table.donor.isin(keep)]
        cnt = tab.compartment.value_counts()
        tab = tab[tab.compartment.isin(cnt[cnt >= 5].index)].drop(columns="tod")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f = cs.Dataset(tab, anchors=[t for t in per if t in cnt.index], waveform=wf).fit(
                n_boot=0, gate=False, targets=sorted(tab.compartment.unique())).table
        est = pd.DataFrame({"amplitude": f.rel_amplitude, "offset_h": f.offset_h})
        pool = np.asarray(tod.index[in_window(tod)] if truth_pool == "window" else tod.index)
        for s in range(args.n_split):
            half = rng.permutation(pool)[: len(pool) // 2]
            iA = np.isin(d_all.resection, half) & np.isin(d_all.resection, pool)
            iB = ~np.isin(d_all.resection, half) & np.isin(d_all.resection, pool)
            tA, tB = timed_truth(d_all.take(np.flatnonzero(iA)), tod), timed_truth(d_all.take(np.flatnonzero(iB)), tod)
            k = est.index.intersection(tA.index).intersection(tB.index)
            u, a, b = (centred_offsets(x, k) for x in (est, tA, tB))
            b = pd.Series(ev.wrap(b - a), index=k) + a  # keep both halves on the same branch of the circle
            u = pd.Series(ev.wrap(u - a), index=k) + a
            kappa = np.cov(u, b)[0, 1] / np.cov(a, b)[0, 1]
            naive = np.polyfit(a, u - a, 1)[0]
            br = k.str.startswith("Brain")
            rows.append(dict(design=design, truth_pool=truth_pool, split=s, kappa=kappa, naive_slope=naive,
                             gap_A=(u - a)[br].mean() - (u - a)[~br].mean(), gap_B=(u - b)[br].mean() - (u - b)[~br].mean(),
                             truth_half_diff_brain=(a - b)[br].mean() - (a - b)[~br].mean()))
        print(design, truth_pool, "done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "compression_iv.csv", index=False)
    print(R.groupby(["design", "truth_pool"])[["kappa", "naive_slope", "gap_A", "truth_half_diff_brain"]]
          .quantile([0.05, 0.5, 0.95]).round(3).to_string())


if __name__ == "__main__":
    main()
