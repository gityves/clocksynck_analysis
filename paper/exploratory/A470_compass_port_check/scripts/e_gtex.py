"""A470 GTEx examples: E1 (intensive care), E6 (brain death, descriptive) and C3 (organ map in working hours).

Inputs: the GTEx v10 multi-tissue table (`common.gtex.load`, genome-wide counts, library-size depth) and the
protected phenotypes (`common.gtex.phenotypes`). Controlled access: phenotypes and times of death are held in memory
and passed to compass; its tables (per compartment, per statistic) stay in the git-ignored output/. No per-donor
table is written (`per_donor` stays False).

Usage (long runs through paper/common/run.sh):
    python e_gtex.py e1|e6|c3 [--jobs 6]
"""

from __future__ import annotations

import argparse
import sys

from _inputs import PAPER, friction, log, run

sys.path.insert(0, str(PAPER / "results/figure_3/scripts/gtex_cues"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402

PH = ["COHORT", "AGE", "SEX"]
OPO, PM = "Organ Donor (OPO)", "Postmortem"


def tissues15():
    import _shared as SH  # the 15 A164 / v2_gtex host tissues and the 12 body tissues
    return list(SH.TISSUES), list(SH.BODY)


def cohort(tissues, hardy=(0, 1, 2), require_tod=True):
    """Genome-wide table and donor table with group labels: fast (Hardy 1-2), ventilated post-mortem (Hardy 0,
    COHORT Postmortem) and organ donors (Hardy 0, OPO). Exact age replaces the bracket midpoint."""
    pb, don = gtex.load(tissues=tissues, hardy=hardy, genes="all", depth="library_size", require_tod=require_tod)
    ph = gtex.phenotypes(PH).reindex(don.index)
    don["age"] = ph.AGE.astype(float).fillna(don.age)
    grp = pd.Series("fast", index=don.index).where(don.hardy.isin([1, 2]))
    grp[(don.hardy == 0) & (ph.COHORT == PM)] = "ventilated"
    grp[(don.hardy == 0) & (ph.COHORT == OPO)] = "organ donor"
    don["group"] = grp
    log(f"GTEx: {pb.donor.nunique()} donors, {pb.compartment.nunique()} tissues, {pb.shape[1]} columns; groups "
        f"{don.group.value_counts().to_dict()}")
    return pb, don


def e1(jobs, timed=True):
    """timed=False: the untimed body verdict (A465: shared rhythm callable when both arms cover the day)."""
    t15, _ = tissues15()
    pb, don = cohort(t15)
    keep = don.index[don.group.isin(["fast", "ventilated"])]
    pb, don = pb[pb.donor.isin(keep)], don.loc[keep]
    return run("e1_icu" if timed else "e1_icu_untimed", pb, donors=don, groups="group", levels=("fast", "ventilated"),
               anchors=t15, covariates=["age", "male", "ischaemic_h"], times="tod" if timed else None,
               sampling="around the clock", n_jobs=jobs)


def e6(jobs):
    t15, body = tissues15()
    pb, don = cohort(body)
    pb = pb[pb.donor.isin(don.index[don.group.notna()])]
    friction("E6", "inputs", "note", "brain death needs three groups in one run (organ donors, ventilated "
             "post-mortem, fast as `baseline`); the old A317 drew organ donors to n 79 over 20 draws, compass uses all")
    return run("e6_brain_death", pb, donors=don[don.group.notna()], groups="group",
               levels=("ventilated", "organ donor"), baseline="fast", anchors=body, sampling="around the clock",
               n_jobs=jobs)


# ---- E5: chronic disease (A164 / A233 labels and modules; A450 RIN) ------------------------------------------------
MET = ["Liver", "Adipose - Subcutaneous", "Adipose - Visceral (Omentum)", "Pancreas", "Muscle - Skeletal"]
HEART = ["Heart - Left Ventricle", "Heart - Atrial Appendage"]
MODULES = {"t2d": MET, "obese": MET, "htn": HEART + ["Artery - Aorta", "Artery - Coronary", "Artery - Tibial",
                                                    "Kidney - Cortex"],
           "ihd": HEART + ["Artery - Coronary", "Artery - Aorta"], "copd": ["Lung"], "smoking": ["Lung"],
           "depression": "brain"}


def labels(cond):
    """1 case, 0 control, NaN excluded (A164 / A233 definitions; protected, in memory only)."""
    p = gtex.phenotypes(["MHT2D", "BMI", "MHHTN", "MHHRTDIS", "MHCOPD", "MHDPRSSN", "MHSMKSTS"])
    ok = lambda x: pd.to_numeric(x, errors="coerce").where(lambda v: v.isin([0, 1]))
    t2d, bmi = ok(p.MHT2D), pd.to_numeric(p.BMI, errors="coerce")
    if cond == "t2d":
        return t2d
    if cond == "obese":
        return pd.Series(np.where(bmi >= 30, 1.0, np.where((bmi >= 18.5) & (bmi < 25) & (t2d == 0), 0.0, np.nan)),
                         index=p.index)
    if cond == "smoking":
        return p.MHSMKSTS.map({"Yes": 1.0, "No": 0.0})
    return ok(p[{"htn": "MHHTN", "ihd": "MHHRTDIS", "copd": "MHCOPD", "depression": "MHDPRSSN"}[cond]])


def e5(jobs, cond):
    import sys as _s
    _s.path.insert(0, str(PAPER / "exploratory/ledger_gaps/scripts"))
    from rin_balance import rin_table
    t15, _ = tissues15()
    mod = MODULES[cond]
    pb, don = gtex.load(tissues=None if mod == "brain" else sorted(set(t15) | set(mod)), hardy=(0, 1, 2), genes="all",
                        depth="library_size", require_tod=False)
    mod = sorted(t for t in pb.compartment.unique() if t.startswith("Brain - ")) if mod == "brain" else mod
    pb = pb[pb.compartment.isin(set(t15) | set(mod))]
    ph = gtex.phenotypes(["AGE"]).reindex(don.index)
    don["age"] = pd.to_numeric(ph.AGE, errors="coerce").fillna(don.age)
    don["cohort"] = np.where(don.hardy == 0, "vent", "fast")
    lab = labels(cond).reindex(don.index)
    don["status"] = lab.map({1.0: "case", 0.0: "control"})
    don = don[don.status.notna()]
    pb = pb[pb.donor.isin(don.index)].copy()
    rin = rin_table()
    pb["rin"] = [rin.get((d, t), np.nan) for d, t in zip(pb.donor, pb.compartment)]
    pb = pb[pb.rin.notna()]
    pb["stratum"] = pb.donor.map(don.cohort)
    log(f"E5 {cond}: {pb.donor.nunique()} donors ({don.status.value_counts().to_dict()}), "
        f"{pb.compartment.nunique()} tissues, module {mod}")
    return run(f"e5_{cond}", pb, donors=don.drop(columns=["tod"]), groups="status", levels=("control", "case"),
               anchors=[t for t in t15 if t in set(pb.compartment)], declared=[t for t in mod if t in set(pb.compartment)],
               covariates=["age", "male", "ischaemic_h", "rin"], margins={"coupling": 0.15},
               sampling="around the clock", n_jobs=jobs)


def c3(jobs):
    """Fast deaths 08-18 h, tissues with >= 20 such donors (A123), anchors 'auto', times = time of death."""
    pb, don = gtex.load(hardy=(1, 2), genes="all", depth="sum", require_tod=True)
    win = don.index[(don.tod >= 8) & (don.tod <= 18)]
    pb = pb[pb.donor.isin(win)]
    n = pb.groupby("compartment").donor.nunique()
    pb = pb[pb.compartment.isin(n.index[n >= 20])]
    log(f"C3: {pb.donor.nunique()} donors died 08-18 h, {pb.compartment.nunique()} tissues")
    return run("c3_working_hours", pb, donors=don.loc[win], anchors="auto", times="tod", sampling="hospital hours",
               n_jobs=jobs)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["e1", "e1_untimed", "e6", "c3", "e5"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--cond", default="t2d")
    a = ap.parse_args()
    limit_threads(1 if a.jobs > 1 else 4)
    if a.which == "e5":
        e5(a.jobs, a.cond)
    elif a.which == "e1_untimed":
        e1(a.jobs, timed=False)
    else:
        {"e1": e1, "e6": e6, "c3": c3}[a.which](a.jobs)
