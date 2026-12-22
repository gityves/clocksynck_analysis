"""The runs of A560 (6) and A561 (power, then score) in the slots the A558 queue leaves free: never more than 7 runs (28 workers) in all.

Starts once the last run of `dispatch_matched.py` has been started. Log: paper/results/logs/a560_a561_dispatch.log.
"""
import os
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
QUEUE, SLOTS = ROOT / "paper/results/logs/a558_dispatch_matched.log", 7
FOLDERS = ("A558_group_baselines", "A560_crohn_macrophage", "A561_lymphocyte_limit")
A560, A561 = (f"paper/exploratory/{f}/scripts/{s}" for f, s in ((FOLDERS[1], "a560.py"), (FOLDERS[2], "a561.py")))
WORK = [("a561_power", [A561, "power"])] + [(f"a560_{c}", [A560, "score", "--set", c]) for c in
                                            ("resident", "mixed0", "mixed1", "mixed2", "mixed3", "mixed4")]


def runs() -> list:
    """Command lines of the run.sh wrappers of the three analyses."""
    out = []
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            try:
                words = (entry / "cmdline").read_bytes().decode().split("\0")
            except OSError:
                continue
            if "bash" in words[0] and "paper/common/run.sh" in words and any(f in w for w in words for f in FOLDERS):
                out.append(words)
    return out


def start(name, arguments):
    env = os.environ | dict(PYTHONPATH=str(Path.home() / ".cache/a558/after/src"), RUN_CAP_GB="10", RUN_LOG_NAME=name,
                            OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.Popen(["bash", "paper/common/run.sh", *arguments, "--jobs", "4"], cwd=ROOT, env=env, start_new_session=True,
                     stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(time.strftime("%H:%M:%S"), "start", name, flush=True)
    time.sleep(5)


while "start esca_random5" not in QUEUE.read_text():
    time.sleep(20)
scored = False
while WORK or not scored:
    alive = runs()
    if WORK and len(alive) < SLOTS:
        start(*WORK.pop(0))
    elif not scored and len(alive) < SLOTS and (ROOT / "paper/exploratory/A561_lymphocyte_limit/output/power.csv").exists():
        start("a561_score", [A561, "score"])
        scored = True
    else:
        time.sleep(20)
while runs():
    time.sleep(20)
print(time.strftime("%H:%M:%S"), "all runs ended", flush=True)
