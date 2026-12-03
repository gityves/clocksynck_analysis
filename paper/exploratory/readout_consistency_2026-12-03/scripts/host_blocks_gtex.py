"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03: "you can perform tests on the gtex without registration"). Does a
tissue's clocksync reading depend on which tissues build its host, and does that dependence track the error against
the timed truth? Motivated by A462 (brain regions read 0.4-0.7 h late on the benchmark's free host).

GTEx fast deaths, the 40 tissues of `gtex_benchmark_40`, global waveform. Hosts:
- free: every tissue an anchor (the benchmark's fit; anchors read leave-one-out);
- periphery: non-brain tissues except pituitary as anchors (the paper's organ map, A263 rule); brain regions read on it;
- brain: the 13 brain regions as anchors; the other tissues read on it.
Truth: `model_truth` (conformal timed loading on the time of death, same donors). Designs: all fast deaths ("full") and
deaths 08-18 h ("window"). Per tissue: centred offset and log2 amplitude, error against the centred truth, coupling.

    host_blocks_gtex.py [--n-boot 0]      -> output/host_blocks_{tissues,summary}.csv (aggregates only)
"""

from __future__ import annotations

import sys
import warnings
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
LN2 = np.log(2.0)


def read(tab, anchors, wf):
    import clocksync as cs

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = cs.Dataset(tab, anchors=anchors, waveform=wf).fit(n_boot=0, gate=False,
                                                                targets=sorted(tab.compartment.unique())).table
    return pd.DataFrame({"amplitude": f.rel_amplitude, "offset_h": f.offset_h, "coupling": f.coupling})


def main():
    ap = cli.parser(__doc__)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B
    import clocksync as cs

    OUT.mkdir(parents=True, exist_ok=True)
    wf = cs.gtex()
    data = B.load(B.working_hours_tissues())
    table = B.clock_table(data)
    tod = B.donor_times(data)
    tissues = sorted(table.compartment.unique())
    brain = [t for t in tissues if t.startswith("Brain -")]
    per = [t for t in tissues if t not in brain and t != "Pituitary"]
    rows = []
    for design in ("full", "window"):
        keep = tod.index[in_window(tod)] if design == "window" else tod.index
        tab = table[table.donor.isin(keep)]
        cnt = tab.compartment.value_counts()
        tab = tab[tab.compartment.isin(cnt[cnt >= 5].index)]
        truth = B.model_truth(tab, wf, tod)
        for host, anchors in (("free", sorted(tab.compartment.unique())), ("periphery", [t for t in per if t in cnt.index]),
                              ("brain", [t for t in brain if t in cnt.index])):
            est = read(tab.drop(columns="tod"), anchors, wf)
            k = est.index.intersection(truth.index)
            e, t = ev.centred(est, k), ev.centred(truth, k)
            for tissue in k:
                rows.append(dict(design=design, host=host, tissue=tissue, brain=tissue in brain,
                                 n=int(cnt[tissue]), offset_h=e.loc[tissue, "offset_h"], truth_offset_h=t.loc[tissue, "offset_h"],
                                 offset_err_h=float(ev.wrap(e.loc[tissue, "offset_h"] - t.loc[tissue, "offset_h"])),
                                 log2_amp_err=float(e.loc[tissue, "log2_amp"] - t.loc[tissue, "log2_amp"]),
                                 coupling=est.loc[tissue, "coupling"]))
            print(design, host, "done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "host_blocks_tissues.csv", index=False)
    S = (R.groupby(["design", "host"])
         .apply(lambda g: pd.Series({
             "brain_minus_other_h": g.offset_err_h[g.brain].mean() - g.offset_err_h[~g.brain].mean(),
             "median_abs_err_brain_h": g.offset_err_h[g.brain].abs().median(),
             "median_abs_err_other_h": g.offset_err_h[~g.brain].abs().median(),
             "sd_err_h": g.offset_err_h.std(), "median_abs_log2_amp_err": g.log2_amp_err.abs().median()}))
         .reset_index())
    S.to_csv(OUT / "host_blocks_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(S.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
