"""A475 Part 2 row 5.3b (A447): within-compartment pattern C of seven cell classes in tumours, one compass call per
cancer on the A447 genome-wide caches (A441 caches for cancer cells and fibroblasts, A447 caches for the others; cohort x
chemistry strata). Anchors = tumour fibroblast, endothelial, mural with >= 5 patients; classes enter the reading with
>= 10 patients (A447 entry rule, `power/counts.csv`). Tables in output/p53b/<cancer>/, per-cancer log lines.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A475_compass_port_followup/scripts/p_53b_classes.py [CANCER ...]
"""
import sys
import time
from pathlib import Path

import pandas as pd

import clocksync as cs
from clocksync.config import limit_threads

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "p53b"
A = HERE.parents[1] / "A401_cancer_timekeeping/output"
KEYS = {"cancer": "tumour:malignant", "fib": "tumour:fibroblast", "endo": "tumour:endothelial", "mural": "tumour:mural",
        "myel": "tumour:myeloid", "tnk": "tumour:T_NK", "bpl": "tumour:B_plasma"}
NAME = {"cancer": "cancer_cells", "fib": "fibroblast", "endo": "endothelial", "mural": "mural", "myel": "myeloid",
        "tnk": "T_NK", "bpl": "B_plasma"}
ANCH = ["tumour:fibroblast", "tumour:endothelial", "tumour:mural"]
META = ["donor", "compartment", "stratum", "depth"]


def frames(c):
    out = {}
    for k in KEYS:
        f = A / ("a441/cache" if k in ("cancer", "fib") else "a447/cache") / f"{'mal' if k == 'cancer' else 'fib' if k == 'fib' else k}_{c}.parquet"
        if f.exists():
            g = pd.read_parquet(f)
            if len(g):
                out[k] = g
    return out


def main(only):
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    N = pd.read_csv(A / "a447/power/counts.csv")
    N = N[N.tier == "map"].set_index("cancer")
    for c in N.index:
        if only and c not in only:
            continue
        ent = [k for k in KEYS if N.loc[c, f"n_{NAME[k]}"] >= 10]
        if not ent or (OUT / c / "pattern.csv").exists():
            continue
        fr = frames(c)
        keep = {k: g for k, g in fr.items() if g.donor.nunique() >= 5}
        if sum(KEYS[k] in ANCH for k in keep) < 2:
            print(c, "fewer than 2 anchor classes with >= 5 patients: skipped", flush=True)
            continue
        genes = sorted(set.intersection(*[set(g.columns) - set(META) - {"n_cells"} for g in keep.values()]))
        T = pd.concat([g[META + genes] for g in keep.values()], ignore_index=True)
        anchors = [a for a in ANCH if a in set(T.compartment)]
        t0 = time.time()
        print(f"{c}: {T.shape}, anchors {anchors}, entering {[NAME[k] for k in ent]}", flush=True)
        res = cs.compass(T, donor="donor", compartment="compartment", stratum="stratum", anchors=anchors,
                         sampling="hospital hours", mode="fast", seed=0, n_jobs=1, out_dir=OUT / c, verbose=False)
        (OUT / c / "summary.txt").write_text(res.summary())
        pd.DataFrame([dict(name=f"p53b_{c}", seconds=round(time.time() - t0), n_jobs=1)]).to_csv(
            HERE.parent / "output/timing_p2.csv", mode="a", header=False, index=False)
        print(c, "done", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
