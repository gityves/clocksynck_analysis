"""A475 Part 3: where does compass spend its time on GTEx? Profiles the stages that dominate the A470 logs (person
volume, the gene-set contrasts) on the E1 table (15 tissues, fast vs ventilated). Prints aggregate timings only.

    python profile_gtex.py
"""

from __future__ import annotations

import cProfile
import io
import pstats
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "exploratory/A470_compass_port_check/scripts"))

import numpy as np  # noqa: E402

import clocksync as cs  # noqa: E402
import importlib  # noqa: E402
C = importlib.import_module("clocksync.compass")
from clocksync.config import limit_threads  # noqa: E402

limit_threads(4)
import e_gtex as E  # noqa: E402


def main():
    t15, _ = E.tissues15()
    pb, don = E.cohort(t15)
    keep = don.index[don.group.isin(["fast", "ventilated"])]
    pb, don = pb[pb.donor.isin(keep)], don.loc[keep]
    wf = cs.waveform.gtex()
    t0 = time.time()
    sets, _ = C._gene_sets(pb, wf, 20, 0)
    print(f"gene sets drawn: {time.time() - t0:.1f} s")
    keepg = set(wf.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
    gcols = set(C._gene_columns(pb))
    pb = pb[[c for c in pb.columns if c in keepg or c not in gcols]]
    t0 = time.time()
    ds = cs.Dataset(pb, anchors=t15, donors=don)
    print(f"Dataset: {time.time() - t0:.1f} s")
    t0 = time.time()
    ds.host(t15[:7])
    print(f"one host fit (7 anchors): {time.time() - t0:.2f} s")
    st = C.SETTINGS["fast"]
    pr = cProfile.Profile()
    t0 = time.time()
    pr.enable()
    lev, null = C._leverage(ds, st["halvings"], 0, st["perm"] // 5)
    pr.disable()
    print(f"person volume, clock genes ({st['halvings']} halvings, {st['perm'] // 5} perms): {time.time() - t0:.1f} s")
    s = io.StringIO()
    pstats.Stats(pr, stream=s).sort_stats("cumulative").print_stats(18)
    print(s.getvalue())
    w = sets["matched"][0]
    t0 = time.time()
    C._leverage(cs.Dataset(pb, anchors=t15, donors=don, waveform=w), max(2, st["halvings"] // 4), 0)
    print(f"person volume, one gene set: {time.time() - t0:.1f} s")
    lab = don.group
    t0 = time.time()
    d = cs.Dataset(pb, anchors=t15, donors=don, waveform=w)
    pr = cProfile.Profile()
    pr.enable()
    d.contrast(lab, levels=("fast", "ventilated"), targets=list(ds.compartments), n_perm=st["gene_set_perm"], n_boot=0,
               host_prior="arm", permutation=C.PERMUTATION)
    pr.disable()
    print(f"contrast on one gene set ({st['gene_set_perm']} perms): {time.time() - t0:.1f} s")
    s = io.StringIO()
    pstats.Stats(pr, stream=s).sort_stats("cumulative").print_stats(15)
    print(s.getvalue())


if __name__ == "__main__":
    main()
