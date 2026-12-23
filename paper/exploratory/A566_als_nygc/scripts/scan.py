"""A566: compass on the ALS post-mortem multi-region cohort (GSE153960).

    python scan.py power [--jobs 1]      # power_only: output/power/
    python scan.py score [--other] [--jobs 4]   # output/als_vs_control (or other_vs_control with --other)
"""
import argparse, sys, time, warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
sys.path.insert(0, str(HERE.parents[2]))
import numpy as np, pandas as pd  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402

SRC = DATA / "als_nygc_gse153960/built"


def load(other=False):
    t = pd.read_parquet(SRC / "als_nygc.parquet")
    d = pd.read_parquet(SRC / "als_nygc_donors.parquet")
    d["grp"] = d.group.map(lambda g: "ALS" if g == "ALS Spectrum MND" else "control" if g.startswith("Non")
                           else "other" if g == "Other Neurological Disorders" else None)
    d = d[d.grp.notna()]
    case = "other" if other else "ALS"
    d = d[d.grp.isin(("control", case))]
    t = t[t.donor.isin(d.index)]
    t = t[t.donor.map(t.groupby("donor").compartment.nunique()) >= 2]
    # strata holding both arms with >= 10 controls
    arm = t.drop_duplicates("donor").assign(g=lambda x: x.donor.map(d.grp)).groupby(["stratum", "g"]).size().unstack(fill_value=0)
    keep = arm.index[(arm.get("control", 0) >= 10) & (arm.get(case, 0) >= 10)]
    t = t[t.stratum.isin(keep)]
    d = d.loc[sorted(t.donor.unique())]
    meta = ["donor", "compartment", "stratum", "depth", "n_cells"]
    genes = [c for c in t.columns if c not in meta]
    tot = t[genes].sum()
    from clocksync.genes import CLOCK_GENES
    clock = [g for g in CLOCK_GENES if g in genes]
    use = [g for g in genes if tot[g] >= 1000 or g in clock]
    t = t[meta + use].reset_index(drop=True)
    return t, d[["grp"]], case, list(keep)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("power", "score"))
    ap.add_argument("--other", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    t, d, case, keep = load(a.other)
    name = ("other" if a.other else "als") + "_vs_control"
    out = OUT / "power" / name if a.what == "power" else OUT / name
    print(time.strftime("%H:%M:%S"), name, a.what, "strata", keep, "arms", d.grp.value_counts().to_dict(),
          "rows", len(t), "genes", t.shape[1] - 5, flush=True)
    res = cs.compass(t, donors=d, groups="grp", levels=("control", case), stratum="stratum", tissue="brain",
                     sampling="around the clock", anchors=None, mode="paper", seed=0, n_jobs=a.jobs,
                     out_dir=out, power_only=a.what == "power")
    res.to_dir(out)
    print(time.strftime("%H:%M:%S"), "done", flush=True)


if __name__ == "__main__":
    main()
