"""Audit check C4: does a difference in sampling window between the arms (no clock change) produce a body-wide
"quieter" verdict (the shared rhythm S = z2 V over the compartments, compass `_body`)?

Design: three stromal anchors and seven organs (amplitude 0.6-1.0, phases -2 ... +2 h, own noise 0.1), 60 + 60 donors,
1,500 non-clock genes, depth 2e6. Scenarios (case arm):
    same       both arms 08-18 h, nothing differs (null)
    narrow     control 08-18 h, case 11-15 h, nothing else differs (a design difference, not a clock change)
    day_night  control around the clock, case 08-18 h (e.g. deaths at any hour vs a hospital-hours cohort)
    quiet07    both arms 08-18 h, every compartment's clock amplitude x 0.7 in the case arm (a true body-wide change)
compass's stage-4 code is called as compass calls it (`_contrast` with aligned permutations, arm prior, host gate per
arm; `_contrast_sets` on 20 + 20 gene sets with 30 permutations each; `_classify`; `_body`; `_body_holm`), fast-mode
counts.

    python check_window.py --reps 20 --jobs 4   ->  output/window/{draws.csv, rates.csv, calls.csv}
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from common import ANCHORS, OUT, WF, arms
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")
BASE = {"fibroblast": (1.0, 0.0, 0.08), "endothelial cell": (0.9, 0.3, 0.08), "pericyte": (0.8, -0.3, 0.08),
        **{f"organ{i}": (0.6 + 0.4 * i / 6, -2 + 4 * i / 6, 0.1) for i in range(7)}}
SCEN = {"same": (((8, 18), (8, 18)), {}), "narrow": (((8, 18), (11, 15)), {}),
        "day_night": (((0, 24), (8, 18)), {}), "quiet07": (((8, 18), (8, 18)), {k: dict(amp=0.7) for k in BASE})}
ST = dict(C.SETTINGS["fast"])
LEVELS = ("control", "case")


def one(scen, seed):
    limit_threads(1)
    windows, change = SCEN[scen]
    t, d = arms(BASE, {"case": change}, n=(60, 60), windows=windows, seed=seed)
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
    b = body.reset_index().rename(columns={"index": "statistic"})
    b = b.assign(scenario=scen, seed=seed, log_V_ratio=float(np.nanmedian(c.table.log_V_ratio.astype(float))),
                 failed_sets=str(failed))
    calls = tab[["manifestation"]].assign(scenario=scen, seed=seed).reset_index()
    return b, calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    res = Parallel(n_jobs=a.jobs)(delayed(one)(s, r) for s in SCEN for r in range(a.reps))
    body = pd.concat([r[0] for r in res], ignore_index=True)
    calls = pd.concat([r[1] for r in res if r[1] is not None], ignore_index=True)
    out = OUT / "window"
    out.mkdir(exist_ok=True)
    body.to_csv(out / "draws.csv", index=False)
    calls.to_csv(out / "calls.csv", index=False)
    rates = (body.groupby(["scenario", "statistic"]).verdict.value_counts(normalize=True).rename("share")
             .reset_index())
    rates.to_csv(out / "rates.csv", index=False)
    print(rates.to_string(index=False))
    print(body.groupby("scenario").log_V_ratio.median())
    called = calls[~calls.manifestation.isin(["undecided", "steady", ""])]
    print("per-compartment calls:", called.groupby("scenario").size().to_dict(), "of",
          calls.groupby("scenario").size().to_dict())


if __name__ == "__main__":
    main()
