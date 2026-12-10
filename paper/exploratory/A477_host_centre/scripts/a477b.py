"""A477 addendum (post hoc, 2026-12-10, user: "if it beats what we are currently giving we should add it ... what will
probably be done is morning vs afternoon"): the three host centrings at hospital hours on the A477 data.

Centrings: subset mean; compass's declared-window prior (`stages.centre`: radius from the tangential spread, side from
the window's midpoint, uniform sampling assumed; host noise sigma^2 from the states' Poisson traces); the geometric
circle fit (A477). GTEx fast deaths 8-18 h and 9-15 h (reference: the full-day ring), breast surgery 08-18 h.
Readouts as A477 (slope h/h, phase SD h, amplitude ratio, centre error) plus the coarse call users make: AUC of the
host phase (unwrapped around its circular mean) for death / resection after vs before mid-window (13 h; 12 h for 9-15).
200 donor bootstraps. Aggregates only (output/a477b.csv).

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A477_host_centre/scripts/a477b.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

import a477 as A
from clocksync import stages as G
from clocksync.moments import _states
from clocksync.waveform import HOURS
import clocksync as cs

MID = {"gtex_8_18": 13.0, "gtex_9_15": 12.0, "breast": 13.0}
WIN = {"gtex_8_18": (8, 18), "gtex_9_15": (9, 15), "breast": (8, 18)}


def prior_centre(h, sig2, window):
    """`stages.centre`'s declared-window centre, on host states h (complex) with noise variance sig2 per axis."""
    host = pd.DataFrame({"x": h.real, "y": h.imag})
    cov = pd.DataFrame({"xx": [sig2] * len(h), "yy": [sig2] * len(h)})
    _, info = G.centre(host, cov, window, seed=0)
    return complex(np.mean(h)) + info["centre"]


def auc(h, c, hour, sign, mid):
    th = sign * np.angle(h - c)
    th = np.angle(np.exp(1j * (th - np.angle(np.mean(np.exp(1j * th))))))  # unwrapped around the circular mean
    late = hour >= mid
    if late.all() or (~late).all():
        return np.nan
    u = mannwhitneyu(th[late], th[~late]).statistic
    return float(u / (late.sum() * (~late).sum()))


def rows_for(name, h, v, hour, sign, c_ref, r_ref, rng):
    out = []
    for b in range(A.N_BOOT + 1):
        i = np.arange(len(h)) if b == 0 else rng.integers(0, len(h), len(h))
        hb, tb, vb = h[i], hour[i], v[i]
        cs_ = {"mean": complex(np.mean(hb)), "prior": prior_centre(hb, float(np.mean(vb)) / 2, WIN[name]),
               "geom": A.centres(hb)["geom"]}
        if c_ref is not None:
            cs_["reference"] = c_ref
        for m, c in cs_.items():
            slope, sd, rad = A.phase_readouts(hb, c, tb, sign)
            out.append(dict(subset=name, boot=b, method=m, slope=slope, sd_h=sd, auc=auc(hb, c, tb, sign, MID[name]),
                            amp_ratio=rad / r_ref if r_ref else np.nan,
                            centre_err=abs(c - c_ref) / r_ref if r_ref else np.nan, n=len(hb)))
    return out


def hosts_with_noise(pb, donor_min):
    wf = cs.gtex()
    xs, vs = _states(pb, wf)
    s = pd.DataFrame({"x": xs, "v": vs, "donor": pb.donor.astype(str).to_numpy()})
    g = s.groupby("donor")
    k = g.size()
    h = g.x.mean()[k >= donor_min]
    v = (g.v.sum() / k ** 2)[k >= donor_min]  # variance of a mean of k states
    return h, v


def main():
    A.limit_threads(4)
    rng = np.random.default_rng(A.SEED + 1)
    import e_gtex as E
    from common import gtex
    from common.datasets.breast_timed_gse233242 import build as B
    t15, _ = E.tissues15()
    pb, don = gtex.load(tissues=t15, hardy=(1, 2), genes="clock", require_tod=True)
    h, v = hosts_with_noise(pb, 3)
    tod = don.tod.copy()
    tod.index = tod.index.astype(str)
    hour = tod.reindex(h.index).to_numpy(float)
    ok = np.isfinite(hour)
    h, v, hour = h.to_numpy(complex)[ok], v.to_numpy(float)[ok], hour[ok]
    c_ref = complex(np.mean(h))
    r_ref = float(np.median(np.abs(h - c_ref)))
    sign = max((1, -1), key=lambda s: abs(np.mean(np.exp(1j * (s * np.angle(h - c_ref) - A.W * hour)))))
    rows = []
    for name in ("gtex_8_18", "gtex_9_15"):
        lo, hi = WIN[name]
        m = (hour >= lo) & (hour < hi)
        rows += rows_for(name, h[m], v[m], hour[m], sign, c_ref, r_ref, rng)
    pbb, donors = B.build()
    hb, vb = hosts_with_noise(pbb, 2)
    d = donors.copy()
    d.index = d.index.astype(str)
    tb = d.resection_h.reindex(hb.index).to_numpy(float)
    okb = np.isfinite(tb)
    hb, vb, tb = hb.to_numpy(complex)[okb], vb.to_numpy(float)[okb], tb[okb]
    cg = A.centres(hb)["geom"]
    sign_b = min((1, -1), key=lambda s: A.phase_readouts(hb, cg, tb, s)[1])
    rows += rows_for("breast", hb, vb, tb, sign_b, None, None, rng)
    res = pd.DataFrame(rows)
    est = res[res.boot == 0].set_index(["subset", "method"])[["n", "slope", "sd_h", "auc", "amp_ratio", "centre_err"]]
    q = res[res.boot > 0].groupby(["subset", "method"])[["slope", "auc", "amp_ratio", "centre_err"]].quantile([.05, .95])
    est = est.join(q.xs(0.05, level=2).add_suffix("_lo")).join(q.xs(0.95, level=2).add_suffix("_hi")).round(3)
    est.to_csv(A.OUT / "a477b.csv")
    print(est.to_string())


if __name__ == "__main__":
    main()
