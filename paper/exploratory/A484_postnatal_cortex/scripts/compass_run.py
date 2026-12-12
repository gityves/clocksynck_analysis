"""A484 addendum (POST HOC, label E; registered_experiments.md "A484 addendum"): the four A484 families read by a full
`clocksync.compass` run (fast mode), for its stage-1 pattern, the shared state's shape (iota: two-dimensional or a line
not excluded), the per-class own iota and the gate.

Input per family: genome-wide donor x class tables (`score.load`), every gene residualised within class on log age
(prenatal: LMP month) and sex (`common.development.adjust`, as A484), written back as counts at the real depths, so
that compass's counting-noise terms stay those of the data. Velmeshev: ARNTL and CIART dropped (unmeasured).

    python compass_run.py [--jobs 8]
Outputs (`../output/compass/<family>/`): compass out_dir files; `../output/compass/summary.csv`.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
sys.path.insert(0, str(HERE.parent))
import clocksync as cs  # noqa: E402
from clocksync import stages as G  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import development as dev  # noqa: E402
import score as S  # noqa: E402

OUT = HERE.parents[1] / "output" / "compass"
FAMS = {"HBCC_5-18": ("HBCC", "5-18"), "HBCC_0-1": ("HBCC", "0-1"),
        "Velmeshev_0-18": ("Velmeshev", "0-18"), "Velmeshev_prenatal": ("Velmeshev", "prenatal")}
MIN_DONORS = 5


def residualised(cnt, ob, drop=()):
    """Genome-wide table (donor, compartment, depth, genes) with each gene residualised within class on age and sex,
    written back at the real depth."""
    genes = [g for g in cnt.columns if g not in drop]
    keep = ob.groupby("compartment").donor.transform("nunique") >= MIN_DONORS
    ob = ob[keep]
    tab = dev.table(cnt, ob, genes)
    tab["depth"] = ob.depth.to_numpy(float)
    cov = lambda g: dev.design(g, "age", 1, ("sex",))  # noqa: E731
    adj, _ = dev.adjust(tab, genes, cov)
    # adjust writes counts at dev.DEPTH in groupby order; map back to each row's real depth
    real = tab.set_index(["donor", "compartment"]).depth
    d = real.reindex(pd.MultiIndex.from_frame(adj[["donor", "compartment"]])).to_numpy(float)
    adj[genes] = adj[genes].to_numpy(float) * (d / dev.DEPTH)[:, None]
    adj["depth"] = d
    return adj[["donor", "compartment", "depth", *genes]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--families", nargs="+", default=list(FAMS))
    a = ap.parse_args()
    limit_threads(2)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    hd = pd.read_csv(S.SRC / "donors.csv").set_index("donor_id")
    hd = hd[hd.disease == "normal"].assign(years=lambda d: d.development_stage.astype(str).map(S.age_years))
    hd = hd[hd.years < 18]
    vd = pd.read_csv(S.VEL / "donors.csv").set_index("donor_id")
    vd = vd[(vd.dataset == "Velmeshev") & (vd.assay == "10x 3' v2")]
    vd = vd.assign(years=vd.development_stage.astype(str).map(S.age_years))
    vd = vd[vd.years < 18]
    data = {"HBCC": S.load(S.SRC, hd, S.klass), "Velmeshev": S.load(S.VEL, vd, S.VCLS.get)}
    print(f"loaded {(time.time() - t0) / 60:.1f} min", flush=True)
    prev = pd.read_csv(OUT / "summary.csv") if (OUT / "summary.csv").exists() else pd.DataFrame()
    rows = prev[~prev.family.isin(a.families)].to_dict("records") if len(prev) else []
    for name, (src, b) in ((k, v) for k, v in FAMS.items() if k in a.families):
        cnt, ob = data[src]
        ob = ob[S.in_bin(ob.years, b)].copy()
        ob["age"] = ob.years if b == "prenatal" else np.log(ob.years + 0.1)
        drop = ("ARNTL", "CIART") if src == "Velmeshev" else ()
        tab = residualised(cnt.loc[ob.index], ob, drop)
        print(f"{name}: {tab.donor.nunique()} donors, classes {tab.compartment.value_counts().to_dict()}", flush=True)
        res = cs.compass(tab, donor="donor", compartment="compartment", tissue="brain", anchors="auto",
                         sampling="hospital hours", mode="fast", seed=484, n_jobs=a.jobs, out_dir=OUT / name,
                         verbose=False)
        (OUT / name / "summary.txt").write_text(str(res))
        pat = res.pattern.copy()
        io = (res.shared or {}).get("iota") or {}
        gate = (res.shared or {}).get("gate")
        for k, r in pat.iterrows():
            rows.append(dict(family=name, compartment=k, **{c: r.get(c) for c in (
                "n", "C", "p_C", "pattern", "beats_gene_sets", "own_iota", "own_iota_hi", "dimension")},
                shared_iota=io.get("iota"), shared_iota_lo=io.get("iota_lo"), shared_iota_hi=io.get("iota_hi"),
                shared_verdict=io.get("verdict"), expected_clock_hospital=io.get("expected_clock"),
                expected_clock_day=G.expected_iota("around the clock"), anchors=",".join(res.anchors.index[res.anchors.anchor].astype(str)),
                gate=str(getattr(gate, "passes", gate))))
        print(f"{time.strftime('%H:%M:%S')} {name} done", flush=True)
        pd.DataFrame(rows).to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
