"""A564: the whole compass run of brain death with the corrected order test (clocksync 0a26e98 or later), as a user would call it.

Data, groups, own group baselines, seed and mode as the run of A558 (`after/brain_death`, order row descriptive, p 0.139). Post hoc: the
test was changed after that result was seen; its size and power come from the simulation of this entry. GTEx: aggregates only.

    RUN_CAP_GB=16 paper/common/run.sh paper/exploratory/A564_order_null/scripts/compass_brain_death.py --jobs 4
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A558_group_baselines/scripts"))
import a558  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.compass import order  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=4)
    jobs = parser.parse_args().jobs
    limit_threads(1)
    warnings.filterwarnings("ignore")
    assert hasattr(order, "_same_order_null"), "clocksync before the corrected order test"
    data, options = a558.design("brain_death")
    started = time.time()
    print(time.strftime("%H:%M:%S"), cs.__file__, sorted(options), flush=True)
    result = cs.compass(data, mode="paper", seed=0, n_jobs=jobs, out_dir=HERE.parents[1] / "output/compass_brain_death", **options)
    print(result, f"\n{(time.time() - started) / 60:.1f} min", flush=True)
