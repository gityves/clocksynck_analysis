"""Audit Part 2.5: why a gene-set contrast has a larger fixed cost than the clock's (15 s vs 6 s in bench_units.py):
cProfile of one gene-set contrast without permutations on the profiling cohort.

    python bench_setfit.py   ->  output/profile/bench_setfit_cprofile.txt
"""
import cProfile
import importlib
import io
import pstats
import warnings

from common import ANCHORS, OUT, WF, big
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")
limit_threads(1)
t, donors = big(150, 30, 1500)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    sets, _ = C._gene_sets(t, WF, 20, 0)
    keep = set(WF.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
    tt = t[[c for c in t.columns if c in keep or c in ("donor", "compartment", "depth")]]
    out = []
    for kind in ("matched", "responsive"):
        w = sets[kind][0]
        ds = Dataset(tt, anchors=list(ANCHORS), donors=donors, waveform=w)
        pr = cProfile.Profile()
        pr.enable()
        ds.contrast(donors.status, levels=("control", "case"), n_perm=0, n_boot=0, host_prior="arm", permutation="aligned")
        pr.disable()
        buf = io.StringIO()
        pstats.Stats(pr, stream=buf).sort_stats("cumulative").print_stats(18)
        out.append(f"==== {kind} set 0: contrast(n_perm=0) ====\n" + buf.getvalue())
(OUT / "profile" / "bench_setfit_cprofile.txt").write_text("\n".join(out))
print("\n".join(out))
