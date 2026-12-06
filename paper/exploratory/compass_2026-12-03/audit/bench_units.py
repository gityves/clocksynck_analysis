"""Audit Part 2.5: unit costs of the operations compass repeats, on the profiling cohort (30 compartments x 150 donors,
1,500 non-clock genes; `common.big`), single process. Each unit is timed (wall, s) and the two heaviest are profiled
(cProfile, cumulative top functions) to attribute their cost. With the counts of `compass.SETTINGS` these give the
cost of each stage in fast and paper mode (extrapolation, labelled as such in the report).

Units:
    dataset_build      Dataset(table, anchors, donors, waveform): projection of every pseudobulk on a waveform
    gate_perm          Dataset.gate per permutation (n = 20) and its parts: cross-covariances per permutation,
                       the acrophase null, the factor fit for `lr` (descriptive, unused by compass)
    contrast_perm      Dataset.contrast (aligned, arm prior) per permutation (n = 20) and its fixed cost (n = 0)
    pattern_perm       stages.pattern (stage-1 coherence null) per permutation (n = 10) over the 30 compartments
    shared_time_perm   Dataset.shared_time per permutation (n = 20)

    python bench_units.py   ->  output/profile/bench_units.csv, output/profile/bench_units_cprofile.txt
"""

import cProfile
import importlib
import io
import pstats
import time
import warnings

import numpy as np
import pandas as pd

from common import ANCHORS, OUT, WF, big
from clocksync import stages as G
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")


def timed(fn, *a, **k):
    t0 = time.time()
    out = fn(*a, **k)
    return out, time.time() - t0


def main():
    limit_threads(1)
    out = OUT / "profile"
    out.mkdir(exist_ok=True)
    t, donors = big(150, 30, 1500)
    lab = donors.status
    rows, prof_txt = [], []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        (sets, _), dt = timed(C._gene_sets, t, WF, 20, 0)
        rows.append(dict(unit="draw gene sets (2 x 20)", seconds=dt, n=1))
        keep = set(WF.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
        tt = t[[c for c in t.columns if c in keep or c in ("donor", "compartment", "depth")]]
        ds, dt = timed(Dataset, tt, anchors=list(ANCHORS), donors=donors, waveform=WF)
        rows.append(dict(unit="dataset_build (clock)", seconds=dt, n=1))
        w = sets["matched"][0]
        _, dt = timed(Dataset, tt, anchors=list(ANCHORS), donors=donors, waveform=w)
        rows.append(dict(unit="dataset_build (one gene set)", seconds=dt, n=1))
        # gate: per permutation, and its parts
        _, dt0 = timed(ds.gate, n_perm=0)
        _, dt20 = timed(ds.gate, n_perm=20)
        rows.append(dict(unit="gate fixed cost (n_perm 0)", seconds=dt0, n=1))
        rows.append(dict(unit="gate per permutation", seconds=(dt20 - dt0) / 20, n=20))
        st = ds.study
        _, dfit = timed(st.fit)
        rows.append(dict(unit="gate: factor fit for lr (unused)", seconds=dfit, n=1))
        pr = cProfile.Profile()
        pr.enable()
        ds.gate(n_perm=20)
        pr.disable()
        buf = io.StringIO()
        pstats.Stats(pr, stream=buf).sort_stats("cumulative").print_stats(25)
        prof_txt.append("==== Dataset.gate(n_perm=20) ====\n" + buf.getvalue())
        # contrast: fixed and per permutation
        _, c0 = timed(ds.contrast, lab, levels=("control", "case"), n_perm=0, n_boot=0, host_prior="arm",
                      require_host_gate_each_arm=True, permutation="aligned")
        _, c20 = timed(ds.contrast, lab, levels=("control", "case"), n_perm=20, n_boot=0, host_prior="arm",
                       require_host_gate_each_arm=True, permutation="aligned")
        rows.append(dict(unit="contrast fixed cost (n_perm 0, arm gates included)", seconds=c0, n=1))
        rows.append(dict(unit="contrast per permutation", seconds=(c20 - c0) / 20, n=20))
        ds_w = Dataset(tt, anchors=list(ANCHORS), donors=donors, waveform=w)
        _, cw0 = timed(ds_w.contrast, lab, levels=("control", "case"), n_perm=0, n_boot=0, host_prior="arm",
                       permutation="aligned")
        _, cw20 = timed(ds_w.contrast, lab, levels=("control", "case"), n_perm=20, n_boot=0, host_prior="arm",
                        permutation="aligned")
        rows.append(dict(unit="gene-set contrast fixed cost", seconds=cw0, n=1))
        rows.append(dict(unit="gene-set contrast per permutation", seconds=(cw20 - cw0) / 20, n=20))
        pr = cProfile.Profile()
        pr.enable()
        ds.contrast(lab, levels=("control", "case"), n_perm=20, n_boot=0, host_prior="arm",
                    require_host_gate_each_arm=True, permutation="aligned")
        pr.disable()
        buf = io.StringIO()
        pstats.Stats(pr, stream=buf).sort_stats("cumulative").print_stats(25)
        prof_txt.append("==== Dataset.contrast(n_perm=20) ====\n" + buf.getvalue())
        # stage 1 coherence null over the 30 compartments
        _, p0 = timed(G.pattern, ds.table, WF, n_perm=0)
        _, p10 = timed(G.pattern, ds.table, WF, n_perm=10)
        rows.append(dict(unit="pattern per permutation (30 compartments)", seconds=(p10 - p0) / 10, n=10))
        # stage 3 shared time
        _, s0 = timed(ds.shared_time, n_perm=0)
        _, s20 = timed(ds.shared_time, n_perm=20)
        rows.append(dict(unit="shared_time fixed cost", seconds=s0, n=1))
        rows.append(dict(unit="shared_time per permutation", seconds=(s20 - s0) / 20, n=20))
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "bench_units.csv", index=False)
    (out / "bench_units_cprofile.txt").write_text("\n\n".join(prof_txt))
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
