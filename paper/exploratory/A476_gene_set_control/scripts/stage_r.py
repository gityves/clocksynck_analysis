"""A476 stage R: the real-data checks of the moment gene-set control (`compass(gene_set_stat="moments")`).

The A475 GTEx designs (E1 timed ICU, age old vs young, E5 per condition; `A475 .../p_gtex.py`) and the A470 C1 design
(hepatocyte Bmal1 knockout, Manella 2021; free host, `A470 .../c_mouse.py c1_free`), rerun unchanged except for the
stage-4 gene-set control. C1 holds the clock genes only: there the control is the off-plane planes alone (flagged), where
A470 ran without any gene-set check. Fast mode, seed 0. Controlled access: GTEx phenotypes and times stay in memory;
compass tables go to the git-ignored output/stage_r/<name>/ (aggregates only reach the report).

    RUN_CAP_GB=20 paper/common/run.sh .../stage_r.py gtex e1 [--jobs 3]
    ... stage_r.py gtex age | gtex e5 --cond htn | c1
Wall time per run: output/stage_r<tag>/timing.csv. output/stage_r/ holds the K5 (fit2) runs, stage_r_k6/ the K6 (fit3), stage_r_k8/ the K8 (fit4, --style fit4).
"""

from __future__ import annotations

import argparse
import importlib
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
OUT = HERE.parent / "output" / "stage_r"
sys.path[:0] = [str(EXP / "A475_compass_port_followup/scripts"), str(EXP / "A470_compass_port_check/scripts"),
                str(EXP.parent)]

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

STAT = "moments"


def run(name, data, n_jobs, **kw):
    """`cs.compass` as A475 (fast, seed 0) with the moment gene-set control; tables in output/stage_r<tag>/<name>/."""
    MOMENT_STYLE = importlib.import_module("clocksync.compass").MOMENT_STYLE
    out = OUT / name
    t0 = time.time()
    res = cs.compass(data, mode="fast", seed=0, n_jobs=n_jobs, out_dir=out, gene_set_stat=STAT, **kw)
    dt = time.time() - t0
    print(res.summary(), flush=True)
    f = OUT / "timing.csv"
    pd.DataFrame([dict(name=name, seconds=round(dt), n_jobs=n_jobs, gene_set_stat=STAT, style=MOMENT_STYLE)]).to_csv(
        f, mode="a", header=not f.exists(), index=False)
    return res


def c1(jobs):
    from common import data
    pb, donors = data.load("manella2021")
    al = donors[donors.feeding == "AL"]
    pb = pb[pb.donor.isin(al.index)].assign(stratum="all")
    return run("c1_manella_blko_free", pb, jobs, donors=al, groups="genotype", levels=("AlbCre", "BLKO"),
               anchors=None, times="zt", sampling="around the clock", species="mouse")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["gtex", "c1"])
    ap.add_argument("design", nargs="?", choices=["e1", "age", "e5"])
    ap.add_argument("--cond", default="htn")
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--tag", default="", help="output under output/stage_r<tag>/ (e.g. _k6: compass MOMENT_STYLE fit3)")
    ap.add_argument("--style", default=None, help="compass MOMENT_STYLE for this run (fit4: A476 K8)")
    a = ap.parse_args()
    OUT = OUT.with_name(OUT.name + a.tag)
    if a.style:
        importlib.import_module("clocksync.compass").MOMENT_STYLE = a.style
    limit_threads(1 if a.jobs > 1 else 4)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.which == "c1":
        c1(a.jobs)
    else:
        import p_gtex
        p_gtex.OUT, p_gtex.run = OUT, run  # the A475 designs, unchanged, through this runner
        if a.design == "e5":
            p_gtex.e5(a.jobs, a.cond, "named")
        else:
            {"e1": p_gtex.e1, "age": p_gtex.age}[a.design](a.jobs)
