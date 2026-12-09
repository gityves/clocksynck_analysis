"""A475 GTEx runs: the A470 reruns (E1 timed, C3, E5 per condition) and the newly ported ledger rows 2.1 / 3.1 / 2.4
(one organ run of fast deaths) and 4.4 (age). Public API, fast mode, seed 0. Controlled access: phenotypes and times
of death stay in memory; compass tables go to the git-ignored output/ (aggregates only reach the report).

    python p_gtex.py e1|c3|organs|age [--jobs 3]
    python p_gtex.py e5 --cond htn [--anchors auto] [--jobs 3]
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
sys.path.insert(0, str(HERE.parents[1] / "A470_compass_port_check/scripts"))
sys.path.insert(0, str(HERE.parents[2]))  # paper/: `common`

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402


def run(name, data, n_jobs, **kw):
    """`cs.compass` with the A470 defaults (fast, seed 0); tables in output/<name>/, wall time in output/timing.csv."""
    out = OUT / name
    t0 = time.time()
    res = cs.compass(data, mode="fast", seed=0, n_jobs=n_jobs, out_dir=out, **kw)
    dt = time.time() - t0
    print(res.summary(), flush=True)
    f = OUT / "timing.csv"
    pd.DataFrame([dict(name=name, seconds=round(dt), n_jobs=n_jobs)]).to_csv(f, mode="a", header=not f.exists(),
                                                                          index=False)
    return res


def e1(jobs):
    import e_gtex as E
    t15, _ = E.tissues15()
    pb, don = E.cohort(t15)
    keep = don.index[don.group.isin(["fast", "ventilated"])]
    return run("e1_icu_timed", pb[pb.donor.isin(keep)], jobs, donors=don.loc[keep], groups="group",
               levels=("fast", "ventilated"), anchors=t15, covariates=["age", "male", "ischaemic_h"], times="tod",
               sampling="around the clock")


def c3(jobs):
    """A470 C3 with the A474 default anchors (anchors='auto': organs by exclusion)."""
    from common import gtex
    pb, don = gtex.load(hardy=(1, 2), genes="all", depth="sum", require_tod=True)
    win = don.index[(don.tod >= 8) & (don.tod <= 18)]
    pb = pb[pb.donor.isin(win)]
    n = pb.groupby("compartment").donor.nunique()
    pb = pb[pb.compartment.isin(n.index[n >= 20])]
    return run("c3_working_hours", pb, jobs, donors=don.loc[win], anchors="auto", times="tod",
               sampling="hospital hours")


def e5(jobs, cond, anchors):
    """A470 E5 design (e_gtex.e5) with the anchors as A470 (the 15 named tissues) or 'auto'."""
    import e_gtex as E
    sys.path.insert(0, str(E.PAPER / "exploratory/ledger_gaps/scripts"))
    from common import gtex
    from rin_balance import rin_table
    t15, _ = E.tissues15()
    mod = E.MODULES[cond]
    pb, don = gtex.load(tissues=None if mod == "brain" else sorted(set(t15) | set(mod)), hardy=(0, 1, 2),
                        genes="all", depth="library_size", require_tod=False)
    mod = sorted(t for t in pb.compartment.unique() if t.startswith("Brain - ")) if mod == "brain" else mod
    pb = pb[pb.compartment.isin(set(t15) | set(mod))]
    ph = gtex.phenotypes(["AGE"]).reindex(don.index)
    don["age"] = pd.to_numeric(ph.AGE, errors="coerce").fillna(don.age)
    don["cohort"] = np.where(don.hardy == 0, "vent", "fast")
    don["status"] = E.labels(cond).reindex(don.index).map({1.0: "case", 0.0: "control"})
    don = don[don.status.notna()]
    pb = pb[pb.donor.isin(don.index)].copy()
    rin = rin_table()
    pb["rin"] = [rin.get((d, t), np.nan) for d, t in zip(pb.donor, pb.compartment)]
    pb = pb[pb.rin.notna()]
    pb["stratum"] = pb.donor.map(don.cohort)
    anc = [t for t in t15 if t in set(pb.compartment)] if anchors == "named" else "auto"
    return run(f"e5_{cond}" + ("" if anchors == "named" else "_auto"), pb, jobs, donors=don.drop(columns=["tod"]),
               groups="status", levels=("control", "case"), anchors=anc, stratum="stratum",
               declared=[t for t in mod if t in set(pb.compartment)], covariates=["age", "male", "ischaemic_h", "rin"],
               margins={"coupling": 0.15}, sampling="around the clock")


def organs(jobs):
    """Rows 2.1 / 3.1 / 2.4: fast deaths (Hardy 1-2) with a recorded time of death, tissues with >= 40 donors, brain
    excluded (the A104 / A294 / A336 design), anchors 'auto', no groups."""
    from common import gtex
    pb, don = gtex.load(hardy=(1, 2), genes="all", depth="library_size", require_tod=True, min_donors=40)
    pb = pb[~pb.compartment.str.startswith("Brain")]
    return run("organs_fast", pb, jobs, donors=don.drop(columns=["tod"]), anchors="auto",
               sampling="around the clock")


def age(jobs):
    """Row 4.4 (A373 / A231 design): old 60-70 vs young 21-49 (exact age), vent and fast cohorts as strata, the 15
    A164 tissues, matched on sex, Hardy class and ischaemic time within cohort."""
    import e_gtex as E
    from common import gtex
    t15, _ = E.tissues15()
    pb, don = gtex.load(tissues=t15, hardy=(0, 1, 2), genes="all", depth="library_size", require_tod=False)
    a = pd.to_numeric(gtex.phenotypes(["AGE"]).reindex(don.index).AGE, errors="coerce")
    don["age_group"] = np.where(a.between(60, 70), "old", np.where(a.between(21, 49), "young", None))
    don["hardy_class"] = "H" + don.hardy.astype(str)
    don["cohort"] = np.where(don.hardy == 0, "vent", "fast")
    don = don[don.age_group.notna()]
    pb = pb[pb.donor.isin(don.index)].copy()
    pb["stratum"] = pb.donor.map(don.cohort)
    return run("age_old_young", pb, jobs, donors=don.drop(columns=["tod", "age"]), groups="age_group",
               levels=("young", "old"), anchors=t15, stratum="stratum",
               covariates=["male", "hardy_class", "ischaemic_h"], sampling="around the clock")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["e1", "c3", "e5", "organs", "age"])
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--cond", default="htn")
    ap.add_argument("--anchors", default="named", choices=["named", "auto"])
    a = ap.parse_args()
    limit_threads(1 if a.jobs > 1 else 4)
    OUT.mkdir(exist_ok=True)
    if a.which == "e5":
        e5(a.jobs, a.cond, a.anchors)
    else:
        {"e1": e1, "c3": c3, "organs": organs, "age": age}[a.which](a.jobs)
