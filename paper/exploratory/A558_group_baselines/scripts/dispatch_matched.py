"""A558, second extension: its runs, longest first, once `dispatch.py` has nothing left to start; never more than --slots A558 runs in all."""
import argparse
import os
import subprocess
import time
from pathlib import Path

import dispatch as first

HERE = "paper/exploratory/A558_group_baselines/scripts"
WORK = [("a164", "a558_matched.py", ["a164"], "own", 4)]
WORK += [(f"a233_{c}", "a558_matched.py", ["a233", "--conditions", c], "own", 4) for c in ("htn", "depression", "copd", "smoking", "ihd")]
WORK += [(f"a235_{c}", "a558_matched.py", ["a235", "--conditions", c], "own", 4) for c in ("t2d", "obese")]
WORK += [("a546", "a558_matched.py", ["a546"], "own", 4), ("a231", "a558_matched.py", ["a231"], "own", 4),
         ("a208", "a558_matched.py", ["a208"], "own", 4), ("a111", "a558_matched.py", ["a111"], "own", 1)]
WORK += [(f"esca_{r}", "a558_esca.py", ["--reading", r], "after", 4)
         for r in ("simulation", "original", "k2", "k3", "random1", "random2", "random3", "random4", "random5")]


def runs_alive() -> int:
    """A558 runs of either queue (their run.sh wrappers)."""
    n = 0
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            try:
                words = (entry / "cmdline").read_bytes().decode().split("\0")
            except OSError:
                continue
            n += "bash" in words[0] and "paper/common/run.sh" in words and any("A558_group_baselines" in w for w in words)
    return n


def first_queue_left() -> int:
    done, now = first.finished(), first.running()
    return sum(run not in done and run not in now for run in first.WORK)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--slots", type=int, default=7)
    a = parser.parse_args()
    while first_queue_left():
        time.sleep(30)
    left = list(WORK)
    while left:
        for name, script, arguments, copy, jobs in left[:max(0, a.slots - runs_alive())]:
            env = os.environ | dict(PYTHONPATH=str(Path.home() / f".cache/a558/{copy}/src"), RUN_CAP_GB="12", RUN_LOG_NAME=f"a558_{name}")
            subprocess.Popen(["bash", "paper/common/run.sh", f"{HERE}/{script}", *arguments, "--jobs", str(jobs)], cwd=first.ROOT, env=env,
                             start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            print(time.strftime("%H:%M:%S"), "start", name, flush=True)
            left = left[1:]
        time.sleep(20)
    while runs_alive():
        time.sleep(20)
    print(time.strftime("%H:%M:%S"), "all runs of the second extension ended", flush=True)
