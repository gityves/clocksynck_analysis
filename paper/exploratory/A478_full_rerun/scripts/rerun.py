"""A478: every A470 / A475 compass run once more on the current clocksync, in paper mode (seed 0).

The designs and loaders are the A470 / A475 ones, imported unchanged; only their `run` helpers are replaced by `run`
below (mode "paper", outputs in output/<name>/ through `to_dir`, wall time in output/timing.csv). Rows whose A475
script called compass at module level (2.3, 5.1, 5.3b) are rebuilt here from the same loaders and filters.

    python rerun.py <row> [--jobs 4] [--caliper 0.2] [--only NAME ...] [--out output_a507]
rows: c1 c1_free c2 c3 c4 e1 e2a e2b (public file route) e3 e4 e5 (--cond) e5_auto (--cond) e6 organs age muther_skin muther_lcl wu
      lesion (--gse) fetal_adrenal p51 p23 (--only organ ...) p53b (--only cancer ...)
With --caliper the run is the matched-within-caliper companion of an unbalanced design (name suffix "_cal02").
GTEx: phenotypes and times of death stay in memory; output/ is git-ignored.
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
PAPER = HERE.parents[2]
A470S = EXP / "A470_compass_port_check/scripts"
A475S = EXP / "A475_compass_port_followup/scripts"
for p in (str(PAPER), str(A470S), str(A475S)):
    sys.path.insert(0, p)

import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

JOBS, CALIPER, MODE = 4, None, "paper"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def run(name, data, *args, n_jobs=None, **kw):
    """`cs.compass` in paper mode, seed 0; tables, settings and summary in output/<name>/ (`to_dir`)."""
    for k in ("mode", "seed", "out_dir", "verbose"):
        kw.pop(k, None)
    if CALIPER is not None:
        kw["match_caliper"] = CALIPER
        name = f"{name}_cal{int(round(CALIPER * 10)):02d}"
    base = OUT if MODE == "paper" else OUT.parent / "output_fast"  # fast: cause triage (paper mode vs code)
    out = base / name
    t0 = time.time()
    import subprocess
    commit = subprocess.run(["git", "-C", str(Path(cs.__file__).resolve().parents[2]), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    log(f"compass {name}: start ({MODE} mode, n_jobs {JOBS}, clocksync {commit})")
    res = cs.compass(data, *args, mode=MODE, seed=0, n_jobs=JOBS, out_dir=out, **kw)
    dt = time.time() - t0
    res.to_dir(out)
    f = base / "timing.csv"
    pd.DataFrame([dict(name=name, seconds=round(dt), n_jobs=JOBS, caliper=CALIPER, clocksync=commit)]).to_csv(
        f, mode="a", header=not f.exists(), index=False)
    log(f"compass {name}: done in {dt / 60:.1f} min")
    return res


def run_p(name, data, n_jobs, **kw):  # the A475 p_gtex signature: run(name, data, n_jobs, **kw)
    return run(name, data, **kw)


def legacy_friction(example, stage, kind, note):  # the A470 loaders' friction notes, kept apart from the A478 log
    f = OUT / "friction_legacy.csv"
    pd.DataFrame([dict(example=example, stage=stage, kind=kind, note=note)]).to_csv(
        f, mode="a", header=not f.exists(), index=False)


def a470(modname):
    import importlib
    m = importlib.import_module(modname)
    m.run, m.friction = run, legacy_friction
    return m


def a475(modname):
    import importlib
    m = importlib.import_module(modname)
    m.run = run_p if modname == "p_gtex" else run
    return m


# ---- rows rebuilt from the A475 module-level scripts --------------------------------------------------------------
def p23(only):
    """Row 2.3: the A429 per-organ pseudobulks, A429 filter (types with >= 10 donors, donors with >= 2 rows)."""
    import p_23_type_offsets as P
    for o in only or P.ORGANS:
        pb = pd.read_parquet(P.DEST / f"pseudobulk_{o}.parquet")
        n = pb.groupby("compartment").donor.nunique()
        pb = pb[pb.compartment.isin(n.index[n >= 10])]
        pb = pb[pb.groupby("donor").compartment.transform("size") >= 2].reset_index(drop=True)
        log(f"2.3 {o}: {pb.donor.nunique()} donors, {pb.compartment.nunique()} types")
        run(f"p23_{o}", pb, donor="donor", compartment="compartment", stratum="stratum", tissue=o, anchors="auto",
            sampling="hospital hours")


def p51():
    """Row 5.1: the 34 A227 cohort tables (A387 `cohort_table`, 14 clock genes), normal stroma as anchors."""
    sys.path.insert(0, str(EXP / "A387_tumour_full_model/scripts"))
    import a387 as R
    T = [R.cohort_table(s) for s in R.M.cohort_list(False)]
    T = pd.concat([t for t in T if t is not None and len(t)], ignore_index=True)
    log(f"5.1: table {T.shape}, {T.donor.nunique()} patients, {T.stratum.nunique()} strata")
    run("p51_tumour_fibroblast", T, donor="donor", compartment="compartment", stratum="stratum", anchors=R.ANCHORS,
        sampling="hospital hours", gene_sets=False)


def p53b(only):
    """Row 5.3b: A447 caches per cancer, classes with >= 10 patients enter (A447 power table)."""
    import p_53b_classes as P
    N = pd.read_csv(P.A / "a447/power/counts.csv")
    N = N[N.tier == "map"].set_index("cancer")
    for c in N.index:
        if only and c not in only:
            continue
        ent = [k for k in P.KEYS if N.loc[c, f"n_{P.NAME[k]}"] >= 10]
        if not ent:
            continue
        keep = {k: g for k, g in P.frames(c).items() if g.donor.nunique() >= 5}
        if sum(P.KEYS[k] in P.ANCH for k in keep) < 2:
            log(f"5.3b {c}: fewer than 2 anchor classes with >= 5 patients: skipped")
            continue
        genes = sorted(set.intersection(*[set(g.columns) - set(P.META) - {"n_cells"} for g in keep.values()]))
        T = pd.concat([g[P.META + genes] for g in keep.values()], ignore_index=True)
        anchors = [a for a in P.ANCH if a in set(T.compartment)]
        log(f"5.3b {c}: {T.shape}, anchors {anchors}")
        run(f"p53b_{c}", T, donor="donor", compartment="compartment", stratum="stratum", anchors=anchors,
            sampling="hospital hours")


def e2b():
    """E2b as a user would call it (A478 correction before running): the A243 file path and its sample sheet, read in
    column chunks by compass; the A470 private reader is not used. Same rows, strata, depth (the sheet's), adjust."""
    DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/natexp/fetal_organs_pooled")
    s = pd.read_csv(DATA / "samples.csv").set_index("id")
    s["donor"] = s.fetus.astype(str) + "@" + s.cohort.astype(str)
    don = s.drop_duplicates("donor").set_index("donor")[["age_weeks"]]
    run("e2b_fetal", DATA / "pseudobulk.parquet", donor="donor", compartment="organ", samples=s, stratum="cohort",
        donors=don, adjust=["age_weeks"], anchors=None, sampling="around the clock")


def main():
    global JOBS, CALIPER, MODE, OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("row")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--caliper", type=float)
    ap.add_argument("--mode", default="paper", choices=("paper", "fast"))
    ap.add_argument("--cond", default="t2d")
    ap.add_argument("--gse")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--out", help="output folder name beside output/ (paper mode; default output)")
    a = ap.parse_args()
    JOBS, CALIPER, MODE = a.jobs, a.caliper, a.mode
    if a.out:
        OUT = OUT.parent / a.out
    limit_threads(1 if JOBS > 1 else 4)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    OUT.mkdir(exist_ok=True)
    r = a.row
    if r in ("c1", "c1_free", "c2"):
        m = a470("c_mouse")
        {"c1": m.c1, "c1_free": m.c1_free, "c2": m.c2}[r](JOBS)
    elif r == "e2b":
        e2b()
    elif r in ("e2a", "e3", "e4", "c4"):
        m = a470("e_cells")
        f = getattr(m, r)
        f(JOBS, a.only) if r in ("e2a", "e3", "c4") else f(JOBS)
    elif r == "e6":
        a470("e_gtex").e6(JOBS)
    elif r in ("e1", "c3", "organs", "age"):
        getattr(a475("p_gtex"), r)(JOBS)
    elif r in ("e5", "e5_auto"):
        a475("p_gtex").e5(JOBS, a.cond, "named" if r == "e5" else "auto")
    elif r in ("muther_skin", "muther_lcl", "wu", "lesion"):
        m = a475("p1_arrays")
        {"muther_skin": lambda: m.muther("skin"), "muther_lcl": lambda: m.muther("lcl"), "wu": m.wu,
         "lesion": lambda: m.lesion(a.gse)}[r]()
    elif r == "fetal_adrenal":
        m = a475("p1_fetal")
        m.run = run
        m.main()
    elif r == "p51":
        p51()
    elif r == "p23":
        p23(a.only)
    elif r == "p53b":
        p53b(a.only)
    else:
        raise SystemExit(f"unknown row {r}")


if __name__ == "__main__":
    main()
