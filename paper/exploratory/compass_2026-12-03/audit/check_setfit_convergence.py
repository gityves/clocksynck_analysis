"""Audit Part 2.5 / Part 1.2: do the host fits behind the gene-set contrasts converge, and does it matter?

`Dataset.contrast` fits its hosts with `_core.host._hosts` (EM, max_iter 5,000) and never checks `FactorFit.converged`;
`rhythms.py` treats a host that has not converged as not estimable (`rhythms.py:66-92`: "a non-converged EM path has
not reached the optimum, so it depends on max_iter and on floating-point rounding"). On the profiling cohort (30
compartments x 150 donors, 1,500 non-clock genes; `common.big`):
  1. convergence (flag, EM maps used) of the full host and the three leave-one-out anchor hosts, for the clock and for
     every fast-mode gene set (20 matched, 20 responsive), on the donors and arms compass uses;
  2. for the first `--refit` sets per family whose hosts did not converge: the observed contrast estimates of every
     compartment (d*, log z2 ratio, log psi ratio, offset) with max_iter 5,000 and with 100,000 (the retry budget of
     `rhythms.py`), and whether the longer fit converges.
`_hosts`'s default max_iter is changed in this process only (no file of clocksync is modified).

    python check_setfit_convergence.py --refit 2 --jobs 2   ->  output/setfit_convergence/{hosts,refit}.csv
"""

import argparse
import importlib
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from common import ANCHORS, OUT, WF, big
from clocksync._core import host as A
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")
LEVELS = ("control", "case")
COLS = dict(coupling="d_star", volume="log_z2_ratio", noise="log_psi_ratio", offset="offset_diff_h")


def cohort():
    t, donors = big(150, 30, 1500)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sets, _ = C._gene_sets(t, WF, 20, 0)
    keep = set(WF.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
    tt = t[[c for c in t.columns if c in keep or c in ("donor", "compartment", "depth")]]
    return tt, donors, sets


def hosts(tt, donors, w, name, max_iter=5000):
    limit_threads(1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = Dataset(tt, anchors=list(ANCHORS), donors=donors, waveform=w)
        d = ds.data
        d = d.take(np.flatnonzero(np.isin(d.resection, donors.index)))
        H = A._hosts(d, list(ANCHORS), list(ANCHORS), max_iter=max_iter)
    return [dict(waveform=name, host="full" if k == "__full__" else f"without {k}", converged=bool(h.converged),
                 em_maps=int(h.n_iter)) for k, h in H.items() if h is not None]


def estimates(tt, donors, w, name, max_iter):
    limit_threads(1)
    A._hosts.__defaults__ = (None, max_iter)  # init, max_iter: this process only
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = Dataset(tt, anchors=list(ANCHORS), donors=donors, waveform=w)
        c = ds.contrast(donors.status, levels=LEVELS, n_perm=0, n_boot=0, host_prior="arm", permutation="aligned")
        d = ds.data
        H = A._hosts(d.take(np.flatnonzero(np.isin(d.resection, donors.index))), list(ANCHORS), list(ANCHORS))
    conv = all(h.converged for h in H.values() if h is not None)
    tab = c.table[[v for v in COLS.values()]].astype(float)
    return tab.assign(waveform=name, max_iter=max_iter, all_hosts_converged=conv).reset_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refit", type=int, default=2)
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    limit_threads(1)
    out = OUT / "setfit_convergence"
    out.mkdir(exist_ok=True)
    tt, donors, sets = cohort()
    named = [("clock", WF)] + [(f"{kind} {i}", w) for kind, ws in sets.items() for i, w in enumerate(ws)]
    h = pd.DataFrame([r for rs in Parallel(n_jobs=a.jobs)(delayed(hosts)(tt, donors, w, n) for n, w in named)
                      for r in rs])
    h.to_csv(out / "hosts.csv", index=False)
    per = h.groupby("waveform").agg(all_converged=("converged", "all"), max_maps=("em_maps", "max"))
    per["family"] = [x.split()[0] for x in per.index]
    print(per.groupby("family").agg(n=("all_converged", "size"), n_all_converged=("all_converged", "sum")))
    bad = [n for n, _ in named if n != "clock" and not per.loc[n, "all_converged"]]
    pick = [n for kind in sets for n in [b for b in bad if b.startswith(kind)][:a.refit]]
    wmap = dict(named)
    tasks = [(n, m) for n in pick for m in (5000, 100_000)]
    r = pd.concat(Parallel(n_jobs=a.jobs)(delayed(estimates)(tt, donors, wmap[n], n, m) for n, m in tasks))
    r.to_csv(out / "refit.csv", index=False)
    wide = r.pivot_table(index=["waveform", "compartment"], columns="max_iter", values=list(COLS.values()))
    diff = pd.DataFrame({ax: (wide[(col, 100_000)] - wide[(col, 5000)]).abs() for ax, col in COLS.items()})
    summ = diff.groupby(level=0).agg(["median", "max"])
    conv = r.groupby(["waveform", "max_iter"]).all_hosts_converged.first().unstack()
    summ.to_csv(out / "refit_summary.csv")
    print(conv)
    print(summ.round(3).to_string())


if __name__ == "__main__":
    main()
