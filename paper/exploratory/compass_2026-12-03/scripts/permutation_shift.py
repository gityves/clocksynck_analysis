"""SOFTWARE CHECK (2026-12-05, user: "measure the p-value shift first for F1"): how far do stage-4 permutation p values
move when every donor keeps its true group's intercept in the permuted fits (`Dataset.contrast(permutation="aligned")`)
instead of plain label permutations? Same data, host, labels and seeds as the compass software checks; only the
permutation null changes (observed statistics are identical by construction).

    brain    GTEx v10, the 12 A92 body tissues, Hardy 0 donors with a time of death (time not read), ventilated
             post-mortem vs organ donors (COHORT, controlled: in memory only, aggregates out); anchors as compass chose
    organs   GTEx v10, the 12 tissues of `examples.organs`, sex contrast, pooled (no age matching)
    table    heart DCM pseudobulk (DCM vs control)

    RUN_CAP_GB=30 paper/common/run.sh permutation_shift.py [--perm 500]
Output: ../output/permutation_shift/pvalues.csv (per data set, compartment and axis: p plain, p aligned)
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
sys.path[:0] = [str(PAPER), str(HERE)]
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402

OUT = HERE.parent / "output" / "permutation_shift"
AXES = dict(coupling="p_star", volume="p_log_z2", noise="p_log_psi", offset="p_offset")


def anchors(name):
    a = pd.read_csv(HERE.parent / "output" / name / "anchors.csv")
    return list(a.compartment[a.anchor])


def brain():
    from claims import BODY
    from common import gtex
    pb, donors = gtex.load(tissues=list(BODY), hardy=(0,), require_tod=True)
    lab = gtex.phenotypes(["COHORT"]).reindex(donors.index).COHORT  # controlled: in memory only
    return pb, anchors("claims/brain"), lab, ("Postmortem", "Organ Donor (OPO)")


def organs():
    from common.gtex import load
    from examples import organs as ex  # noqa: F401  (tissue list below is the example's)
    tissues = ["Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Adipose - Subcutaneous",
               "Artery - Tibial", "Muscle - Skeletal", "Thyroid", "Esophagus - Mucosa", "Colon - Transverse",
               "Brain - Cortex", "Pituitary"]
    pb, donors = load(tissues=tissues, require_tod=False)
    return pb, anchors("organs"), donors.male.astype(str), None


def table():
    from common.data import load
    pb, donors = load("heart_dcm")
    grp = [c for c in donors.columns if donors[c].astype(str).isin(["case", "control"]).any()][0]
    return pb, anchors("table"), donors[grp].astype(str), ("control", "case")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perm", type=int, default=500)
    a = ap.parse_args()
    limit_threads()
    warnings.simplefilter("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, fn in dict(brain=brain, organs=organs, table=table).items():
        pb, anc, lab, levels = fn()
        lab = lab.dropna()
        levels = levels or tuple(sorted(set(lab))[:2])
        ds = Dataset(pb, anchors=anc)
        res = {}
        for mode in ("plain", "aligned"):
            c = ds.contrast(lab, levels=levels, n_perm=a.perm, n_boot=0, seed=0, host_prior="arm",
                            permutation=mode)
            res[mode] = c.table
            print(f"{name} {mode} done", flush=True)
        for k in res["plain"].index:
            for ax, col in AXES.items():
                if col in res["plain"]:
                    rows.append(dict(data=name, compartment=k, axis=ax, p_plain=res["plain"].loc[k, col],
                                     p_aligned=res["aligned"].loc[k, col]))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "pvalues.csv", index=False)
    d["ratio"] = d.p_aligned / d.p_plain
    print(d.groupby(["data", "axis"]).agg(median_ratio=("ratio", "median"), below05_plain=("p_plain", lambda x: (x < .05).sum()),
                                          below05_aligned=("p_aligned", lambda x: (x < .05).sum()), n=("ratio", "size")).round(3))


if __name__ == "__main__":
    main()
