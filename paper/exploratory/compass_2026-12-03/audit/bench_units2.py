"""Audit Part 2.5: unit costs of the stage-3 and stage-4 operations that `bench_units.py` does not time, on the same
profiling cohort (30 compartments x 150 donors, 1,500 non-clock genes; `common.big`), single process. With the counts
of `compass.SETTINGS` they give the paper-mode cost of the stages the paper-mode profile does not reach
(extrapolation, labelled as such in the report).

Units (wall, s):
    main contrast per bootstrap     `_contrast` (30 targets, arm prior, arm gates) with n_boot 10 minus n_boot 0
    one-target contrast             contrast with targets=[k] (as `_refine_mde`, `_bracket`): fixed cost, per permutation
    spike + rebuild                 `power.spike` and the Dataset rebuild of one `_refine_mde` job
    drop bootstrap pair             `_gene_drop`: resample 14-gene and core-loop Datasets, contrast both (n_perm 0)
    host reliability                `_host_reliability(ds, 10)` (paper and fast use max(4, halvings // 2) = 10)
    shape-null data set             `stages.shape_null` with one data set: fixed cost, per permutation
    fit per bootstrap               `Dataset.fit` (stage 3; gate=False: compass passes the stage-2 gate, which
                                    is not re-run) with n_boot 10 minus n_boot 0
    shared time per gene set        `Dataset.shared_time` with 4 gene sets (30 permutations each) minus without
    contamination reach             `stages.contamination_reach` for one compartment, n_rep 1, 60 permutations
    gene noise                      `_gene_noise` (stage 3)

    python bench_units2.py   ->  output/profile/bench_units2.csv
"""

import importlib
import time
import warnings

import numpy as np
import pandas as pd

from common import ANCHORS, OUT, WF, big
from clocksync import power
from clocksync import stages as G
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")
LEVELS = ("control", "case")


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
    rows = []
    add = lambda unit, s, n=1: rows.append(dict(unit=unit, seconds=s, n=n))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sets, _ = C._gene_sets(t, WF, 20, 0)
        keep = set(WF.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
        tt = t[[c for c in t.columns if c in keep or c in ("donor", "compartment", "depth")]]
        ds = Dataset(tt, anchors=list(ANCHORS), donors=donors, waveform=WF)
        comps = list(ds.compartments)
        # main contrast: bootstraps
        _, b0 = timed(C._contrast, ds, lab, LEVELS, comps, [], 0, 0, 0)
        _, b10 = timed(C._contrast, ds, lab, LEVELS, comps, [], 0, 10, 0)
        add("main contrast per bootstrap", (b10 - b0) / 10, 10)
        # one-target contrast (refine_mde, bracket)
        k = "type05"
        one = lambda n: ds.contrast(lab, levels=LEVELS, targets=[k], n_perm=n, n_boot=0, seed=0, host_prior="arm",
                                    permutation="aligned")
        _, o0 = timed(one, 0)
        _, o20 = timed(one, 20)
        add("one-target contrast fixed cost", o0)
        add("one-target contrast per permutation", (o20 - o0) / 20, 20)
        # refine_mde job: spike and rebuild
        case = lab.index[lab == LEVELS[1]]
        t0 = time.time()
        sp = power.spike(ds, k, case, "volume", 0.5, np.random.default_rng(0))
        Dataset(sp, anchors=ds.anchors, donors=ds.donors, waveform=ds.waveform, mixed_strata=ds.mixed_strata,
                shapes=ds.shapes)
        add("spike + rebuild (one refine_mde job)", time.time() - t0)
        # gene drop: bootstrap pair and host reliability
        dc = Dataset(ds.table.rename(columns={"resection": "donor"}), anchors=ds.anchors, donors=ds.donors,
                     waveform=ds.waveform, mixed_strata=ds.mixed_strata, drop_genes=list(C.TRIO))
        t0 = time.time()
        for b in range(3):
            pair = [x.resample(np.random.default_rng([0, 336, b])) for x in (ds, dc)]
            names = pd.Series(pair[0].data.resection).drop_duplicates()
            lb = pd.Series(names.str.split("#").str[0].map(lab).to_numpy(), index=names.to_numpy()).dropna()
            for x in pair:
                x.contrast(lb, levels=LEVELS, targets=comps, n_perm=0, n_boot=0, host_prior="arm")
        add("drop bootstrap pair", (time.time() - t0) / 3, 3)
        _, hr = timed(C._host_reliability, ds, 10, 0)
        add("host reliability (10 halvings)", hr)
        # real-shape null: one data set
        _, s0 = timed(G.shape_null, ds, lab, LEVELS, "hospital hours", 1, 0, 0)
        _, s20 = timed(G.shape_null, ds, lab, LEVELS, "hospital hours", 1, 20, 0)
        add("shape-null data set fixed cost", s0)
        add("shape-null data set per permutation", (s20 - s0) / 20, 20)
        # stage 3
        _, f0 = timed(ds.fit, n_boot=0, seed=0, gate=False)  # compass passes the stage-2 gate: not re-run
        _, f10 = timed(ds.fit, n_boot=10, seed=0, gate=False)
        add("fit fixed cost", f0)
        add("fit per bootstrap", (f10 - f0) / 10, 10)
        four = {kind: ws[:2] for kind, ws in sets.items()}
        _, h0 = timed(ds.shared_time, n_perm=50, seed=0)
        _, h4 = timed(ds.shared_time, n_perm=50, seed=0, gene_sets=four, n_perm_sets=30)
        add("shared time per gene set (30 permutations)", (h4 - h0) / 4, 4)
        _, cr = timed(G.contamination_reach, ds, k, n_rep=1, n_perm=60, seed=0)
        add("contamination reach (one compartment, n_rep 1, 60 permutations)", cr)
        reading = ds.fit(n_boot=0, seed=0, gate=False).table
        _, gn = timed(C._gene_noise, ds, tt, donors, list(ANCHORS), WF, reading, 0)
        add("gene noise (stage 3)", gn)
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "bench_units2.csv", index=False)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
