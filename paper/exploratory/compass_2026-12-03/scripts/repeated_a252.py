"""Software check of `cs.repeated` against A252 (H252.1 GSE118280, exact times; H252.2 seven studies, assumed times).

Loads the A252 data with its own loader (`A252_elapsed_time/scripts/compute_a252.py`, values as natural logs, given to
`repeated` as log2), runs `cs.repeated` with 2000 permutations and 200 sets per family, and writes the pooled rows and
the intervals to output/repeated_a252/. Post hoc: A252 is scored; the calibrated gene-set test is new.

    python repeated_a252.py
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A252_elapsed_time/scripts"))
import clocksync as cs  # noqa: E402
import compute_a252 as A  # noqa: E402

OUT = HERE.parent / "output/repeated_a252"


def main():
    warnings.simplefilter("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    parts = []
    for acc in ["GSE118280"] + [d for d, v in A.DS.items() if v[3] == "pooled"]:
        y, sh = A.load(acc)
        t = (y.loc[:, ~y.columns.duplicated()] / np.log(2)).reset_index(drop=True)
        t["unit"], t["elapsed"], t["study"], t["t0"] = sh.unit.to_numpy(), sh.elapsed_h.to_numpy(float), acc, A.DS[acc][1]
        parts.append(t)
    pooled, ints = {}, []
    for name, sel in (("H252.1", parts[:1]), ("H252.2", parts[1:])):
        common = sorted(set.intersection(*[set(p.columns) for p in sel]))
        t = pd.concat([p[common] for p in sel], ignore_index=True)
        r = cs.repeated(t, unit="unit", hours="elapsed", t0="t0", cohort="study", counts=False, n_perm=2000, n_sets=200)
        print(name, r.summary(), sep="\n", flush=True)
        pooled[name] = r.pooled
        ints.append(r.intervals.assign(family=name))
    pd.DataFrame(pooled).T.to_csv(OUT / "pooled.csv")
    pd.concat(ints).to_csv(OUT / "intervals.csv", index=False)


if __name__ == "__main__":
    main()
