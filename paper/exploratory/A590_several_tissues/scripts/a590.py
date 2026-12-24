"""A590 (registered in paper/docs/registered_experiments.md): clocks of several tissues of one person, disease against control.

    python a590.py power|score <cohort ...> [--jobs 5]     # ../output/{power/,}<cohort>/
"""
import argparse
import sys
import time
import traceback
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER), str(PAPER / "exploratory/A582_disease_outputs/scripts")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync import inputs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402

OUT = HERE.parents[1] / "output"
# cohort -> (bundle, values, covariates, tissue, sampling)
COHORTS = {"ad_harvard": ("brain_hbtrc_gse44772", "log2", ["age", "sex", "pmi", "ph", "rin"], "brain", "around the clock"),
           "ad_sinai": ("brain_ad_gse84422", "log2", ["age", "sex", "postmortem interval minutes", "ph"], "brain", "around the clock"),
           "ad_banner": ("brain_ad_gse118553", "log2", ["age", "sex"], "brain", "around the clock"),
           "huntington": ("hd_brain_gse3790", "log2", [], "brain", "around the clock"),
           "sjogren": ("sjogren_glands_gse173808", "counts", ["age", "sex"], None, "hospital hours")}


def load(name):
    b, values, cov, tissue, sampling = COHORTS[name]
    m = pd.read_csv(ROOT / b / "meta.csv", dtype={"sample": str, "person": str})
    m = m[m.arm.isin(("case", "control"))].drop_duplicates(["person", "tissue"])
    m = m[m.person.map(m.groupby("person").tissue.nunique()) >= 2]
    x = pd.read_parquet(ROOT / b / "expr.parquet")
    x.index = x.index.astype(str)
    x = x.loc[m["sample"]]
    if (ROOT / b / "level.csv").exists():                            # ratio arrays: mean level of the gene (CPM) from a sequenced cohort, as in A582
        lv = pd.read_csv(ROOT / b / "level.csv", index_col=0).iloc[:, 0]
        x = x.loc[:, x.columns.isin(lv.index[lv >= 1]) | x.columns.isin(CLOCK_GENES)]
        x = x + np.log2(lv.reindex(x.columns).fillna(1.0).clip(lower=0.1)).to_numpy()
    x = x.loc[:, x.notna().mean() > .8]
    x = x.fillna(x.mean())
    x, depth, note = inputs.to_counts(x, values)
    keep = [g for g in x.columns if g in CLOCK_GENES or x[g].sum() >= 1000]
    t = pd.concat([pd.DataFrame(dict(donor=m.person.to_numpy(), compartment=[f"{'brain' if tissue else 'gland'}:{v}" for v in m.tissue], depth=np.asarray(depth, float)), index=x.index), x[keep]], axis=1)
    d = m.groupby("person").agg(arm=("arm", "first"), **{f"c{i}": (c, "first" if c == "sex" else "mean") for i, c in enumerate(cov)}).rename(columns={f"c{i}": c for i, c in enumerate(cov)})
    return t.reset_index(drop=True), d, cov, tissue, sampling, note


def main():
    a = argparse.ArgumentParser()
    a.add_argument("what", choices=("power", "score"))
    a.add_argument("cohorts", nargs="+", choices=list(COHORTS))
    a.add_argument("--jobs", type=int, default=5)
    a = a.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    for name in a.cohorts:
        t, d, cov, tissue, sampling, note = load(name)
        out = OUT / ("power/" if a.what == "power" else "") / name
        print(time.strftime("%H:%M:%S"), name, a.what, d.arm.value_counts().to_dict(), t.compartment.nunique(), "tissues", "genes", t.shape[1] - 3, note, flush=True)
        try:
            r = cs.compass(t, donors=d, groups="arm", levels=("control", "case"), covariates=cov, sampling=sampling, anchors=sorted(t.compartment.unique()),
                           mode="paper", seed=0, n_jobs=a.jobs, out_dir=out, power_only=a.what == "power", **(dict(tissue=tissue) if tissue else {}))
            r.to_dir(out)
        except Exception as e:                                       # one cohort that cannot run does not stop the others
            print(name, "FAILED", type(e).__name__, e, flush=True)
            traceback.print_exc()
    print(time.strftime("%H:%M:%S"), "done", flush=True)


if __name__ == "__main__":
    main()
