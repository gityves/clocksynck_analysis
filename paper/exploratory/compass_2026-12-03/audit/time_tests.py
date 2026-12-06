"""Audit, author's concern 11 ("one end-to-end test group takes about 12 minutes"): wall time of every test in
clocksync's `tests/test_compass.py` on one worker (one BLAS thread), without writing a pytest cache or bytecode into the
clocksync tree.

    RUN_CAP_GB=8 paper/common/run.sh time_tests.py   ->  output/test_compass_durations.txt
"""

import os
import subprocess
import sys
import time
from pathlib import Path

import clocksync
from common import OUT
from clocksync.config import limit_threads


def main():
    limit_threads(1)
    root = Path(clocksync.__file__).resolve().parents[2]  # the clocksync repository (src layout)
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1"}
    out = OUT / "test_compass_durations.txt"
    t0 = time.time()
    with open(out, "w") as f:
        rc = subprocess.run([sys.executable, "-m", "pytest", "tests/test_compass.py", "-p", "no:cacheprovider", "-q",
                             "--durations=0"], cwd=root, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
    with open(out, "a") as f:
        f.write(f"\nwall time {time.time() - t0:.0f} s, pytest exit code {rc}\n")
    print(f"wall time {time.time() - t0:.0f} s, pytest exit code {rc}")


if __name__ == "__main__":
    main()
