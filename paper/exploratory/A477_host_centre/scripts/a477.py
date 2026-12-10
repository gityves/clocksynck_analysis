"""A477: real-data check of host circle centring at hospital hours (registered 2026-12-10, registered_experiments.md).

GTEx fast deaths (Hardy 1-2, recorded time of death): host = per-donor mean of the 15 named anchors' clock-plane states
(>= 3 anchors); reference centre = mean over all fast deaths (deaths at every hour). Subsets 8-18 h (primary) and
9-15 h: centre fitted on the subset alone by its mean, an algebraic (Kasa) fit and a geometric least-squares fit.
GSE233242 breast surgery: host = mean of normal and tumour states, resection hour 08-18 h.

Readouts: slope of the host phase on the recorded hour (1 + slope of the wrapped residual), phase error SD after the
mean offset, amplitude ratio (median radius / reference radius), centre error / reference radius; 200 donor bootstraps.
The direction of the phase (clockwise or not on the plane) is a gauge: chosen once on all GTEx fast deaths (and, for the
breast, by the smaller residual SD).

Controlled access: times of death stay in memory; only aggregates are written (output/a477.csv).

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A477_host_centre/scripts/a477.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
OUT = HERE.parent / "output"
sys.path[:0] = [str(EXP / "A470_compass_port_check/scripts"), str(EXP / "A475_compass_port_followup/scripts"),
                str(EXP.parent)]

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.moments import _states, circle_centre  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402

N_BOOT, SEED = 200, 20261210
W = 2 * np.pi / 24


def geom_centre(z, c0):
    r0 = float(np.mean(np.abs(z - c0)))
    s = least_squares(lambda p: np.abs(z - complex(p[0], p[1])) - p[2], [c0.real, c0.imag, r0])
    return complex(s.x[0], s.x[1])


def centres(h):
    c = {"mean": complex(np.mean(h)), "kasa": circle_centre(h)}
    c["geom"] = geom_centre(h, c["kasa"])
    return c


def phase_readouts(h, c, hour, sign):
    """(slope h/h, residual SD h, median radius) of host states h around centre c against the recorded hour."""
    th = sign * np.angle(h - c)
    r = np.angle(np.exp(1j * (th - W * hour)))
    r = np.angle(np.exp(1j * (r - np.angle(np.mean(np.exp(1j * r))))))  # remove the mean offset (gauge)
    slope = 1.0 + np.polyfit(hour, r / W, 1)[0]
    return slope, float(np.std(r / W)), float(np.median(np.abs(h - c)))


def gtex_hosts():
    import e_gtex as E
    from common import gtex
    t15, _ = E.tissues15()
    pb, don = gtex.load(tissues=t15, hardy=(1, 2), genes="clock", require_tod=True)
    wf = cs.gtex()
    xs, _ = _states(pb, wf)
    s = pd.DataFrame({"x": xs, "donor": pb.donor.astype(str).to_numpy()})
    g = s.groupby("donor").x
    h = g.mean()[g.size() >= 3]
    tod = don.tod.copy()
    tod.index = tod.index.astype(str)
    return h.to_numpy(complex), tod.reindex(h.index).to_numpy(float)


def breast_hosts():
    from common.datasets.breast_timed_gse233242 import build as B
    pb, donors = B.build()
    wf = cs.gtex()
    xs, _ = _states(pb, wf)
    s = pd.DataFrame({"x": xs, "donor": pb.donor.astype(str).to_numpy()})
    g = s.groupby("donor").x
    h = g.mean()[g.size() == 2]
    d = donors.copy()
    d.index = d.index.astype(str)
    return h.to_numpy(complex), d.resection_h.reindex(h.index).to_numpy(float)


def subset_rows(name, h, hour, sign, c_ref=None, r_ref=None, rng=None):
    rows = []
    for b in range(N_BOOT + 1):
        i = np.arange(len(h)) if b == 0 else rng.integers(0, len(h), len(h))
        hb, tb = h[i], hour[i]
        cs_ = centres(hb)
        if c_ref is not None:
            cs_["reference"] = c_ref
        for m, c in cs_.items():
            slope, sd, rad = phase_readouts(hb, c, tb, sign)
            rows.append(dict(subset=name, boot=b, method=m, slope=slope, sd_h=sd,
                             amp_ratio=rad / r_ref if r_ref else np.nan,
                             centre_err=abs(c - c_ref) / r_ref if r_ref else np.nan, n=len(hb)))
    return rows


def summarise(d):
    est = d[d.boot == 0].set_index(["subset", "method"])[["n", "slope", "sd_h", "amp_ratio", "centre_err"]]
    q = d[d.boot > 0].groupby(["subset", "method"])[["slope", "sd_h", "amp_ratio", "centre_err"]].quantile([0.05, 0.95])
    lo, hi = q.xs(0.05, level=2).add_suffix("_lo"), q.xs(0.95, level=2).add_suffix("_hi")
    return est.join(lo).join(hi)


def main():
    limit_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    h, hour = gtex_hosts()
    ok = np.isfinite(hour)
    h, hour = h[ok], hour[ok]
    c_ref = complex(np.mean(h))
    r_ref = float(np.median(np.abs(h - c_ref)))
    cov = np.cov(np.vstack([h.real, h.imag]))
    ev = np.sort(np.linalg.eigvalsh(cov))
    # gauge: phase direction with the larger circular correlation on all fast deaths (reference centre)
    sign = max((1, -1), key=lambda s: abs(np.mean(np.exp(1j * (s * np.angle(h - c_ref) - W * hour)))))
    rows = subset_rows("gtex_all", h, hour, sign, c_ref, r_ref, rng)
    for name, (lo, hi) in (("gtex_8_18", (8, 18)), ("gtex_9_15", (9, 15))):
        m = (hour >= lo) & (hour < hi)
        rows += subset_rows(name, h[m], hour[m], sign, c_ref, r_ref, rng)
    hb, tb = breast_hosts()
    okb = np.isfinite(tb)
    hb, tb = hb[okb], tb[okb]
    cb = centres(hb)["geom"]
    sign_b = min((1, -1), key=lambda s: phase_readouts(hb, cb, tb, s)[1])
    rows += subset_rows("breast", hb, tb, sign_b, rng=rng)
    d = pd.DataFrame(rows)
    res = summarise(d).round(3)
    res.to_csv(OUT / "a477.csv")
    print(f"GTEx fast deaths with >= 3 anchors and a time of death: {len(h)}; reference radius {r_ref:.3f}; "
          f"host anisotropy (axis ratio) {np.sqrt(ev[1] / ev[0]):.2f}; breast patients {len(hb)}")
    print(res.to_string())


if __name__ == "__main__":
    main()
