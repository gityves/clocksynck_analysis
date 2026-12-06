"""Audit check C3: is compass's exposure detection limit right? compass (`_exposure`) takes the SD of a trend's
permutation null as |estimate / z|, with z = (t statistic - null median of t) / null SD of t (`trend._z`). Here the same
permutation draws give the SD of the estimate's own null directly; the two are compared on data without any trend.

Design: as the compass unit test (`test_exposure_trend`): four exposure levels x 30 donors, three stromal anchors and an
epithelial compartment plus two more organs, around the clock, depth 2e6; every compartment's mean is the same at every
level (mesor_sd 0; the unit test leaves the anchors' default, which gives each level its own anchor means, a batch
effect aligned with the exposure). Scenario `null`: nothing changes with the exposure; `trend`: the epithelial
amplitude falls 1.0, 0.85, 0.7, 0.55 over the levels (the others stay).

    python check_exposure_mde.py --reps 20 --null 200   ->  output/exposure_mde/{draws.csv, summary.csv}
"""

import argparse
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from common import ANCHORS, OUT, WF
from clocksync.config import limit_threads
from clocksync.dataset import Dataset
from clocksync._core import covariate as Ccov
from clocksync._core import host as A
from clocksync._core import trend as T
from clocksync.simulate import Compartment, simulate

EST = T.ESTIMANDS  # locked_amp, drift_h, gamma, coupling_slope
STAT = T._STAT


def cohort(seed, trend=False):
    parts = []
    for j in range(4):
        amp = (1.0, 0.85, 0.7, 0.55)[j] if trend else 1.0
        comps = {"fibroblast": Compartment(1.0, 0.05, mesor_sd=0),
                 "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05, mesor_sd=0),
                 "pericyte": Compartment(0.8, 0.08, mesor_sd=0), "epithelial": Compartment(amp, 0.08, mesor_sd=0),
                 "organA": Compartment(0.7 * np.exp(-0.4j), 0.1, mesor_sd=0),
                 "organB": Compartment(0.5 * np.exp(0.5j), 0.15, mesor_sd=0)}
        t, _ = simulate(WF, comps, n=30, window_h=(0, 24), seed=1000 * seed + 40 + j, depth=2e6)
        parts.append(t.assign(resection=f"e{j}_" + t.resection))
    t = pd.concat(parts, ignore_index=True)
    ids = sorted(set(t.resection))
    donors = pd.DataFrame({"dose": [float(d[1]) for d in ids]}, index=ids)
    return t.rename(columns={"resection": "donor"}), donors


def one(seed, n_null, scenario="null"):
    limit_threads(1)
    t, donors = cohort(seed, scenario == "trend")
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = Dataset(t, anchors=list(ANCHORS), donors=donors, waveform=WF)
        xs = ds._donor_values("dose").astype(float)
        xs = xs[xs.index.isin(set(ds.table.resection))].dropna()
        xs = xs - xs.median()
        H = A._hosts(ds.data, ds.anchors, ds.compartments)
        for i, k in enumerate(ds.compartments):
            if H.get(k) is None:
                continue
            obs = Ccov.on_host(ds.data, k, H[k], xs)
            nd = T.permutation_null(ds.data, k, H[k], xs, n_null, np.random.default_rng([seed, i]), obs["x0"])
            m = len(EST)
            for j, e in enumerate(EST):
                z = T._z(obs[STAT[e]], nd[:, j])
                est = obs[e]
                sd_compass = abs(est / z) if np.isfinite(z) and z != 0 else np.nan
                sd_true = float(np.nanstd(nd[:, m + j], ddof=1))
                rows.append(dict(scenario=scenario, seed=seed, compartment=k, estimand=e, estimate=est, z=z, sd_compass=sd_compass,
                                 sd_estimate_null=sd_true, ratio=sd_compass / sd_true if sd_true > 0 else np.nan))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--null", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    d = pd.concat(Parallel(n_jobs=a.jobs)(delayed(one)(s, a.null, sc) for sc in ("null", "trend")
                                          for s in range(a.reps)), ignore_index=True)
    out = OUT / "exposure_mde"
    out.mkdir(exist_ok=True)
    d.to_csv(out / "draws.csv", index=False)
    d["absz_lt1"] = d.z.abs() < 1
    g = d.groupby(["scenario", "estimand"])
    s = g.ratio.describe(percentiles=[0.05, 0.25, 0.5, 0.75, 0.95])
    s["share_off_by_2x"] = g.ratio.apply(lambda r: float(np.mean((r < 0.5) | (r > 2))))
    s["share_off_by_2x_when_absz_lt1"] = d[d.absz_lt1].groupby(["scenario", "estimand"]).ratio.apply(
        lambda r: float(np.mean((r < 0.5) | (r > 2))))
    s.to_csv(out / "summary.csv")
    print(s.to_string())


if __name__ == "__main__":
    main()
