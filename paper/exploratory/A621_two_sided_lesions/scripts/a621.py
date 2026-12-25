"""A621: gum disease, carotid plaque and uterine fibroid through the compass with the lesion test that works in both
directions (paper mode, seed 0, inputs of A478 through the A475 loader). Checks that every column A478 saved is unchanged.

    python a621.py            -> output/<series>/, output/lesions.csv, output/unchanged.csv
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
EXPLORATORY = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(EXPLORATORY / "A475_compass_port_followup/scripts"))
import p1_arrays as arrays  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

LESIONS = {"GSE16134": "gum disease", "GSE43292": "carotid plaque", "GSE192352": "uterine fibroid"}


def compass(name, data, **kw):
    r = cs.compass(data, mode="paper", seed=0, n_jobs=1, out_dir=OUT / name, **kw)
    print(name, r.summary(), sep="\n", flush=True)
    return r


def inputs(series):
    """(expression, compass arguments) of one series, as A478 read it."""
    arrays.run = lambda name, data, **kw: (data, kw)
    return arrays.lesion(series)


def one(series):
    limit_threads(1)
    data, kw = inputs(series)
    compass(f"lesion_{series}", data, **kw)
    return pd.read_csv(OUT / f"lesion_{series}" / "details" / "pairs.csv").assign(series=series, lesion=LESIONS[series])


def main():
    with ProcessPoolExecutor(3) as pool:
        table = pd.concat(pool.map(one, LESIONS), ignore_index=True)
    table.to_csv(OUT / "lesions.csv", index=False)
    rows = []
    for series, new in table.set_index("series").iterrows():
        old = pd.read_csv(EXPLORATORY / f"A478_full_rerun/output/lesion_{series}/pairs.csv").iloc[0]
        for c in old.index.intersection(new.index):
            if c.startswith("Unnamed"):
                continue
            same = str(old[c]) == str(new[c]) or (isinstance(old[c], float) and (abs(old[c] - new[c]) < 1e-9 or (
                pd.isna(old[c]) and pd.isna(new[c]))))
            rows.append(dict(series=series, column=c, old=old[c], new=new[c], same=same))
    pd.DataFrame(rows).to_csv(OUT / "unchanged.csv", index=False)
    print(pd.DataFrame(rows).groupby("series").same.agg(["sum", "size"]))


if __name__ == "__main__":
    main()
