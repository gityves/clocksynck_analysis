"""A568: compass on the multi-region psychiatric cohorts, as registered.

    python scan.py power <contrast ...> [--jobs 4]    # label permutations only: output/power/<contrast>/
    python scan.py score <contrast ...> [--jobs 4]    # output/<contrast>/
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402

RNA = ("GSE80655", "GSE202537")
# contrast -> (table, cohorts, groups called "case")
CONTRASTS = {"psychosis": ("rnaseq", RNA, ("scz", "bip")), "schizophrenia": ("rnaseq", RNA, ("scz",)), "bipolar": ("rnaseq", RNA, ("bip",)),
             "depression": ("rnaseq", ("GSE80655", "GSE102556"), ("mdd",)), "arrays_psychosis": ("arrays", ("GSE53987",), ("scz", "bip")),
             "arrays_depression": ("arrays", ("GSE53987",), ("mdd",)), "hour_of_death": ("rnaseq", ("GSE202537",), ("scz", "bip"))}
META = ["donor", "compartment", "stratum", "depth"]


def load(name):
    table, cohorts, cases = CONTRASTS[name]
    t, d = pd.read_parquet(OUT / f"tables/{table}.parquet"), pd.read_parquet(OUT / "tables/donors.parquet")
    d = d[d.cohort.isin(cohorts) & d.grp.isin(("control", *cases))].assign(arm=lambda x: np.where(x.grp == "control", "control", "case"))
    t = t[t.donor.isin(d.index)]
    t = t[t.donor.map(t.groupby("donor").compartment.nunique()) >= 2].reset_index(drop=True)
    genes = t.columns.difference(META)
    keep = [g for g in genes if g in CLOCK_GENES or t[g].sum() >= 1000]
    return t[META + keep], d.loc[sorted(t.donor.unique())]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("what", choices=("power", "score"))
    parser.add_argument("contrasts", nargs="+", choices=list(CONTRASTS))
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    for name in a.contrasts:
        t, d = load(name)
        out = OUT / ("power/" if a.what == "power" else "") / name
        print(time.strftime("%H:%M:%S"), name, a.what, d.arm.value_counts().to_dict(), t.compartment.value_counts().to_dict(), "genes", t.shape[1] - 4, flush=True)
        extra = dict(times="tod") if name == "hour_of_death" else {}
        try:
            result = cs.compass(t, donors=d, groups="arm", levels=("control", "case"), covariates=["age", "sex", "PMI", "pH"], tissue="brain", sampling="around the clock",
                                anchors=None, mode="paper", seed=0, n_jobs=a.jobs, out_dir=out, power_only=a.what == "power", **extra)
            result.to_dir(out)
        except Exception as e:  # one contrast that cannot run does not stop the others
            print(name, "FAILED", type(e).__name__, e, flush=True)
    print(time.strftime("%H:%M:%S"), "done", flush=True)


if __name__ == "__main__":
    main()
