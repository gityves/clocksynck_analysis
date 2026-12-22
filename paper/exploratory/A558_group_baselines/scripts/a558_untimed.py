"""A558, fourth extension: intensive care in compass without the recorded times (the body's rhythm is read on the shared rhythm, with its gene sets).

    PYTHONPATH=~/.cache/a558/after/src python a558_untimed.py --design intensive_care | intensive_care_cal02 [--jobs 4]
Output: ../output/untimed/<design>/
"""
import argparse
import warnings

import a558
import clocksync as cs
from clocksync.config import limit_threads

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--design", required=True)
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    warnings.simplefilter("ignore")
    limit_threads(1)
    data, options = a558.design(a.design)
    options.pop("times")
    result = cs.compass(data, mode="paper", seed=0, n_jobs=a.jobs, out_dir=a558.OUT / "untimed" / a.design, **options)
    print(result.body[["estimate", "lo", "hi", "p", "p_holm", "call", "verdict"]].to_string())
