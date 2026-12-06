"""Audit Part 2.5: resources of one compass run on a synthetic cohort of realistic size (30 compartments x 150 donors,
1,500 non-clock genes, hospital hours, two arms with three planted changes so that stage 4 makes calls).

Each stage helper of `clocksync.compass` (and the `stages` functions it calls) is wrapped by a timer that records wall
time, CPU time of the main process and the peak resident memory of the process tree (sampled every 0.2 s) during the
call. With --jobs 1 every computation runs in the main process, so CPU time is the stage's cost; with --jobs > 1 a
stage whose main-process CPU stays close to its wall time did not run in parallel (n_jobs not honoured there).
Calls are nested (e.g. `_contrast_sets` inside `_compare`): the table gives inclusive times per helper.

    python profile_compass.py --mode fast --jobs 1 [--cprofile]   ->  output/profile/<mode>_j<jobs>{.csv,_calls.csv,
                                                                       _cprofile.txt,_summary.txt}
    python profile_compass.py --mode paper --jobs 4 --stop-after 'stage 4: contrast on'   (long: through run.sh)
"""

import argparse
import functools
import importlib
import os
import threading
import time
import warnings

import numpy as np
import pandas as pd
import psutil

from common import OUT, big
from clocksync.config import limit_threads

C = importlib.import_module("clocksync.compass")
from clocksync import stages as G  # noqa: E402

WRAP_C = ["_pattern_sets", "_gate_sets", "_gate_passes", "_shared_time", "_gene_noise", "_contamination", "_compare",
          "_contrast", "_contrast_sets", "_classify", "_refine_mde", "_body", "_body_stats", "_arrangement",
          "_order_vs_baseline", "_bracket", "_shape_null", "_gene_drop", "_host_reliability", "_person_volume",
          "_exposure", "_pairs", "_timed"]
WRAP_G = ["pattern", "bound", "iota", "own_iota", "ambient_upper", "contamination_reach", "shape_null", "centre"]


class Sampler(threading.Thread):
    """RSS of this process and its children every `dt` s."""

    def __init__(self, dt=0.2):
        super().__init__(daemon=True)
        self.dt, self.t, self.rss, self.stop = dt, [], [], False
        self.p = psutil.Process(os.getpid())

    def run(self):
        while not self.stop:
            try:
                r = self.p.memory_info().rss + sum(c.memory_info().rss for c in self.p.children(recursive=True))
            except psutil.Error:
                r = np.nan
            self.t.append(time.time())
            self.rss.append(r)
            time.sleep(self.dt)

    def peak(self, a, b):
        t, r = np.array(self.t), np.array(self.rss, float)
        m = (t >= a) & (t <= b + self.dt)
        return float(np.nanmax(r[m])) / 2 ** 30 if m.any() else np.nan


CALLS = []


class StopRun(Exception):
    pass


def wrap(mod, name, label):
    f = getattr(mod, name)

    @functools.wraps(f)
    def g(*a, **k):
        t0, c0 = time.time(), time.process_time()
        try:
            return f(*a, **k)
        finally:
            CALLS.append(dict(fn=label, start=t0, wall_s=time.time() - t0, cpu_s=time.process_time() - c0))
    setattr(mod, name, g)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="fast")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--cprofile", action="store_true")
    ap.add_argument("--donors", type=int, default=150)
    ap.add_argument("--comps", type=int, default=30)
    ap.add_argument("--genes", type=int, default=1500)
    ap.add_argument("--tag", default="")
    ap.add_argument("--stop-after", default=None, help="stop when compass announces a stage starting with this text "
                    "(e.g. 'stage 4'); the stages before it are timed")
    a = ap.parse_args()
    limit_threads(1)
    out = OUT / "profile"
    out.mkdir(exist_ok=True)
    name = f"{a.mode}_j{a.jobs}{a.tag}"
    t, donors = big(a.donors, a.comps, a.genes)
    print(f"cohort: {len(t)} pseudobulks, {t.shape[1]} columns, {t.donor.nunique()} donors", flush=True)
    for n in WRAP_C:
        wrap(C, n, n)
    for n in WRAP_G:
        wrap(G, n, "stages." + n)
    marks = []
    say0 = C._say

    def say(msg):
        if a.stop_after and msg.startswith(a.stop_after):
            raise StopRun(msg)
        marks.append(dict(msg=msg, t=time.time(), cpu=time.process_time()))
        say0(msg)
    C._say = say
    s = Sampler()
    s.start()
    prof = None
    if a.cprofile:
        import cProfile
        prof = cProfile.Profile()
        prof.enable()
    t0 = time.time()
    res = None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = C.compass(t, donors=donors, groups="status", levels=("control", "case"), anchors="auto",
                            sampling="hospital hours", mode=a.mode, n_jobs=a.jobs, verbose=True)
    except StopRun as e:
        print(f"stopped at: {e}", flush=True)
    total = time.time() - t0
    if prof is not None:
        prof.disable()
        import io
        import pstats
        buf = io.StringIO()
        pstats.Stats(prof, stream=buf).sort_stats("cumulative").print_stats(60)
        buf2 = io.StringIO()
        pstats.Stats(prof, stream=buf2).sort_stats("tottime").print_stats(40)
        (out / f"{name}_cprofile.txt").write_text(buf.getvalue() + "\n\n==== by tottime ====\n" + buf2.getvalue())
    s.stop = True
    s.join()
    calls = pd.DataFrame(CALLS)
    calls["peak_gb"] = [s.peak(r.start, r.start + r.wall_s) for r in calls.itertuples()]
    calls.to_csv(out / f"{name}_calls.csv", index=False)
    tab = calls.groupby("fn").agg(n_calls=("wall_s", "size"), wall_s=("wall_s", "sum"), cpu_main_s=("cpu_s", "sum"),
                                  peak_gb=("peak_gb", "max")).sort_values("wall_s", ascending=False)
    tab["share_of_run"] = tab.wall_s / total
    tab.to_csv(out / f"{name}.csv")
    m = pd.DataFrame(marks)
    if len(m):
        m["wall_s"] = np.diff(np.r_[m.t.to_numpy(), t0 + total])
        m["cpu_main_s"] = np.diff(np.r_[m.cpu.to_numpy(), time.process_time()])
        m["peak_gb"] = [s.peak(a_, a_ + w) for a_, w in zip(m.t, m.wall_s)]
        m[["msg", "wall_s", "cpu_main_s", "peak_gb"]].to_csv(out / f"{name}_stages.csv", index=False)
    txt = (f"mode {a.mode}, n_jobs {a.jobs}, cohort {a.comps} compartments x {a.donors} donors x {a.genes} genes\n"
           f"total wall {total:.0f} s, peak RSS {max(s.rss) / 2 ** 30:.2f} GB\n\n{tab.to_string()}\n\n"
           + (m[["msg", "wall_s", "cpu_main_s", "peak_gb"]].to_string() if len(m) else "") + "\n\n"
           + (res.summary() if res is not None else f"(stopped before '{a.stop_after}')"))
    (out / f"{name}_summary.txt").write_text(txt)
    print(txt[:4000], flush=True)


if __name__ == "__main__":
    main()
