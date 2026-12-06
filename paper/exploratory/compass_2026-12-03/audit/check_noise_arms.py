"""Audit, author's concern 3: group contrasts were judged unaffected by gene-level noise because both arms carry the same
share. What if the arms differ in gene-level noise (disease-driven non-clock variation, fewer cells per pseudobulk) or
in depth, with no clock change?

Design as `check_window.py` (three stromal anchors and seven organs, 60 + 60 donors, both arms 08-18 h, 1,500 non-clock
genes); compass's stage-4 code as compass calls it (fast-mode counts). Scenarios:
    same020       gene-level noise SD 0.20 in both arms, clock and non-clock genes alike (null at this noise level)
    noisier_case  control 0.20, case 0.35 (every gene, clock and non-clock: the gene sets carry the same rise)
    shallow_case  0.20 in both arms; case pseudobulks at a tenth of the depth (2e5 vs 2e6 counts; counting noise is
                  modelled, gene noise is not)
Per cohort: the per-compartment manifestation and the body-wide verdicts.

    RUN_CAP_GB=16 paper/common/run.sh check_noise_arms.py --reps 8 --jobs 4  ->  output/noise_arms/{draws.csv, calls.csv,
                                                                                  rates.csv}
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from check_window import BASE, LEVELS, ST
from common import ANCHORS, GENES, OUT, WF, arms
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")
SCEN = {"same020": ((0.20, 0.20), (2e6, 2e6)), "noisier_case": ((0.20, 0.35), (2e6, 2e6)),
        "shallow_case": ((0.20, 0.20), (2e6, 2e5))}


def genome_rows(t, taus, n=1500, seed=1):
    """Non-clock genes with row-specific gene-level noise SD (same gene means in both arms)."""
    from clocksync._core.controls import RESPONSIVE_GENES
    rng = np.random.default_rng(seed)
    lf = np.log(t[GENES].to_numpy(float).mean(0) / t.depth.mean())
    names = list(RESPONSIVE_GENES) + [f"G{i}" for i in range(n - len(RESPONSIVE_GENES))]
    mu = rng.uniform(lf.min() - 1, lf.max() + 1, len(names))
    eta = rng.normal(0, 1, (len(t), len(names))) * np.asarray(taus, float)[:, None]
    x = rng.poisson(t.depth.to_numpy()[:, None] * np.exp(mu + eta)).astype(float)
    return pd.concat([t.reset_index(drop=True), pd.DataFrame(x, columns=names)], axis=1)


def cohort(scen, seed):
    (tau0, tau1), (dep0, dep1) = SCEN[scen]
    parts, dons = [], []
    for lab, tau, dep, s in ((LEVELS[0], tau0, dep0, seed), (LEVELS[1], tau1, dep1, seed + 500)):
        t, d = arms(BASE, None, n=(60,), windows=((8, 18),), seed=s, tau=tau, depth=dep, labels=(lab,),
                    with_genome=False)
        parts.append(t.assign(_tau=tau))
        dons.append(d)
    t = pd.concat(parts, ignore_index=True)
    t = genome_rows(t.drop(columns="_tau"), t._tau.to_numpy(), seed=seed + 101)
    return t, pd.concat(dons)


def one(scen, seed):
    limit_threads(1)
    t, d = cohort(scen, seed)
    lab = d.status
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sets, _ = C._gene_sets(t, WF, ST["gene_sets"], seed)
        keep = set(WF.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
        t = t[[c for c in t.columns if c in keep or c in ("donor", "compartment", "depth")]]
        ds = Dataset(t, anchors=list(ANCHORS), donors=d, waveform=WF)
        targets = ds.compartments
        c = C._contrast(ds, lab, LEVELS, targets, [], ST["perm"], 0, seed)
        if c.table.get("status", pd.Series(dtype=str)).astype(str).str.startswith("not estimable").all():
            return pd.DataFrame([dict(scenario=scen, seed=seed, statistic="(arm gate failed)", verdict="n/a")]), None
        ks = [k for k in targets if str(c.table.status.get(k, "")) == "ok"]
        q95, set_body, failed = C._contrast_sets(t, list(ANCHORS), d, sets, lab, LEVELS, targets, False,
                                                 ST["gene_set_perm"], 1, body_ks=ks)
        tab = C._classify(c, [], C.MARGINS, LEVELS, q95, True, set())
        body = C._body_holm(C._body(c, ks, set_body, C.MARGINS, True))
    b = body.reset_index().rename(columns={"index": "statistic"}).assign(scenario=scen, seed=seed,
                                                                           failed_sets=str(failed))
    cols = ["manifestation"] + [f"call_{a}" for a in C.AXES] + ["log_psi_ratio", "d_star", "log_z2_ratio"]
    calls = tab[[x for x in cols if x in tab]].assign(scenario=scen, seed=seed).reset_index()
    return b, calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=8)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    res = Parallel(n_jobs=a.jobs)(delayed(one)(s, r) for s in SCEN for r in range(a.reps))
    body = pd.concat([r[0] for r in res], ignore_index=True)
    calls = pd.concat([r[1] for r in res if r[1] is not None], ignore_index=True)
    out = OUT / "noise_arms"
    out.mkdir(exist_ok=True)
    body.to_csv(out / "draws.csv", index=False)
    calls.to_csv(out / "calls.csv", index=False)
    rates = (body.groupby(["scenario", "statistic"]).verdict.value_counts(normalize=True).rename("share")
             .reset_index())
    rates.to_csv(out / "rates.csv", index=False)
    print(rates.to_string(index=False))
    for a in C.AXES:
        print(a, calls.groupby("scenario")[f"call_{a}"].value_counts(normalize=True).round(3).to_dict())


if __name__ == "__main__":
    main()
