"""A492 (registered in paper/docs/registered_experiments.md, "A492"): do the A489 patients' tumour fibroblasts (and cancer
cells) carry a readable clock? A441 signed coherence C of the 14 clock genes and the clock state's coupling |rho| to
the host f, each against 200 matched companions, on exactly the A489 units.

    paper/common/run.sh paper/exploratory/A488_cancer_outputs/scripts/a492.py --jobs 4  -> output/a492/{tests,per_cancer}.csv
"""
from __future__ import annotations

import argparse
import glob
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

import a488 as R
import a489 as V
from clocksync.config import limit_threads
from clocksync.decompose import signed_coherence
from clocksync.paired import pseudo_waveforms

SEED = 492
BASE = R.BASE
_W: dict = {}


def readouts(u: V.Unit, wf, f):
    c = u.G[list(wf.genes)].to_numpy(float)
    y = u.R @ np.log((c + 0.5) / u.depth[:, None])
    return dict(C=float(signed_coherence(y, wf)), rho=abs(R.ccorr(u.z(wf), f)))


def task(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    u, f = _W["units"][unit][c], _W["host"][unit][c]
    obs = readouts(u, BASE, f)
    rng = np.random.default_rng([SEED, ("cancer", "fibroblast").index(unit), _W["k"][c]])
    comp = [readouts(u, w, f) for w in pseudo_waveforms(u.log_mean, R.N_SET, rng, BASE, "matched")]
    return unit, c, obs, comp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    limit_threads(1)
    t0 = time.time()
    out = R.OUT / "a492"
    out.mkdir(parents=True, exist_ok=True)
    built = set()
    for f in glob.glob(str(R.S.OUT / "cache/half_*_patients.csv")):
        built |= set(pd.read_csv(f).donor)
    donors = pd.read_csv(V.CACHE / "donors.csv")
    rest = donors[~donors.donor.isin(built)]
    cancers = [c for c, n in rest.groupby("cancer").donor.nunique().items() if n >= R.S.MIN_PATIENTS]
    A = pd.read_parquet(V.CACHE / "anchors.parquet")
    units, host = {}, {}
    for unit, key, pre in (("cancer", "full", "mal"), ("fibroblast", "loo", "fib")):
        units[unit], host[unit] = {}, {}
        for c in cancers:
            fpath = V.CACHE / f"{pre}_{c}.parquet"
            hs = R.Q.host_states(A, c) if fpath.exists() else {}
            if key not in hs:
                continue
            fr = hs[key]
            fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
            G = pd.read_parquet(fpath)
            G = G[G.donor.isin(set(rest.donor)) & G.donor.isin(fmap)]
            if G.donor.nunique() < R.S.MIN_PATIENTS:
                continue
            u = V.Unit(G)
            fv = np.array([fmap[d] for d in u.G.donor])
            units[unit][c], host[unit][c] = u, u.R @ fv.real + 1j * (u.R @ fv.imag)
    allc = sorted({c for v in units.values() for c in v})
    _W.update(units=units, host=host, k={c: i for i, c in enumerate(allc)})
    with Pool(args.jobs) as pool:
        res = pool.map(task, [(u, c) for u in units for c in units[u]], chunksize=1)
    per, rows = [], []
    for u in units:
        rr = [r for r in res if r[0] == u]
        w = np.array([units[u][c].n for _, c, _, _ in rr], float)
        row = dict(unit=u, cancers=len(rr), patients=int(w.sum()))
        for k in ("C", "rho"):
            o = float((w * np.array([r[2][k] for r in rr])).sum() / w.sum())
            cm = np.array([(w * np.array([r[3][j][k] for r in rr])).sum() / w.sum() for j in range(R.N_SET)])
            row.update({k: o, f"{k}_comp_q95": float(np.quantile(cm, 0.95)), f"{k}_comp_pct": float(np.mean(cm < o))})
        rows.append(row)
        for _, c, o, cm in rr:
            per.append(dict(unit=u, cancer=c, patients=units[u][c].n, C=o["C"], rho=o["rho"],
                            C_comp_q95=float(np.quantile([x["C"] for x in cm], 0.95)),
                            rho_comp_q95=float(np.quantile([x["rho"] for x in cm], 0.95))))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 220)
    R.log("tests\n" + T.round(3).to_string(index=False))
    R.log("per cancer\n" + pd.DataFrame(per).round(3).to_string(index=False))
    R.log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
