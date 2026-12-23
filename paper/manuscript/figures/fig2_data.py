"""Aggregates drawn in Figure 2 (GTEx: controlled access, only bins with >= 5 donors and fitted parameters are written).

waves    data/fig2_waves.csv: per tissue, the clock state against the recorded hour of death in sudden deaths, projected on
         the axis of the genes that peak at 9 h (PER3, DBP, TEF): cosine fitted on the donors (mean, amplitude, crest) and the
         means of 3 h bins. Illustration of the recorded-time map (A123, A270).
persons  data/fig2_persons.csv: the same wave in donors whose OTHER organs are loud or quiet. For a donor and an organ j the
         donor's state is read from its other organs (each divided by the organ's own complex gain, weighted by the
         squared gain), its length is the donor's volume, and donors are split at the median within organ j; organ j's own
         state, divided by its gain, is then averaged over organs per hour-of-death bin. Organ j never enters the split.
         Illustration of the person volume scored in A336.

    python fig2_data.py
"""
import sys
import warnings

import numpy as np
import pandas as pd

from _common import DATA, PAPER

sys.path.insert(0, str(PAPER))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from common import gtex  # noqa: E402
from rings import log_fractions  # noqa: E402
import figdata as D  # noqa: E402

AXIS_H, BIN, MIN_N = 9.0, 3.0, 5


def states(pb, wf):
    X = np.column_stack([np.asarray(wf.amp) * np.cos(wf.psi), np.asarray(wf.amp) * np.sin(wf.psi)])
    y = log_fractions(pb, list(wf.genes))
    y = y - pd.DataFrame(y).groupby(pb.compartment.to_numpy()).transform("mean").to_numpy()
    b = np.linalg.lstsq(X, y.T, rcond=None)[0]
    return b[0] + 1j * b[1]


def fit(z, tod):
    """Complex amplitude g of z = m + g exp(i w t) (both senses are not needed: the clock turns forward)."""
    A = np.column_stack([np.ones(len(tod)), np.exp(1j * tod / HOURS)])
    m, g = np.linalg.lstsq(A, z, rcond=None)[0]
    return m, g


def main():
    limit_threads(2)
    warnings.filterwarnings("ignore")
    wf = cs.gtex()
    gain = D.gain_table()
    pb, don = gtex.load(tissues=list(gain.index), hardy=gtex.FAST)
    pb = pb.assign(z=states(pb, wf), tod=pb.donor.map(don.tod))
    rows, g = [], {}
    axis = np.exp(-1j * AXIS_H / HOURS)
    for tissue, t in pb.groupby("compartment"):
        z, tod = t.z.to_numpy(), t.tod.to_numpy(float)
        m, a = fit(z, tod)
        g[tissue] = a
        rows.append(dict(tissue=tissue, kind="fit", hour=np.nan, value=np.nan, n=len(t), amplitude=abs(a),
                         crest_h=(AXIS_H - np.angle(a) * HOURS) % 24))
        b = np.floor(tod / BIN).astype(int) % int(24 / BIN)
        w = np.real((z - m) * axis)
        for k in np.unique(b):
            if (b == k).sum() >= MIN_N:
                rows.append(dict(tissue=tissue, kind="bin", hour=(k + 0.5) * BIN, value=w[b == k].mean(), n=int((b == k).sum())))
    pd.DataFrame(rows).to_csv(DATA / "fig2_waves.csv", index=False)

    solid = [t for t in gain.index if t not in ("Whole Blood", "Testis")]
    p = pb[pb.compartment.isin(solid)]
    p = p.assign(re=p.z.to_numpy().real, im=p.z.to_numpy().imag)
    for c in ("re", "im"):
        p[c] -= p.groupby("compartment")[c].transform("mean")
    Z = p.pivot(index="donor", columns="compartment", values="re") + 1j * p.pivot(index="donor", columns="compartment", values="im")
    G = np.array([g[t] for t in Z.columns])
    tod = don.tod.reindex(Z.index).to_numpy(float)
    V, M = np.nan_to_num(Z.to_numpy()), np.isfinite(Z.to_numpy(complex).real)
    out = []
    for j, tissue in enumerate(Z.columns):
        rest = np.arange(len(G)) != j
        w = M[:, rest] * np.abs(G[rest]) ** 2
        host = (M[:, rest] * V[:, rest] * np.conj(G[rest])).sum(1) / np.maximum(w.sum(1), 1e-9)
        ok = M[:, j] & (M[:, rest].sum(1) >= 6)
        loud = np.abs(host) > np.median(np.abs(host[ok]))
        u = V[:, j] / G[j]
        out.append(pd.DataFrame(dict(donor=np.flatnonzero(ok), loud=loud[ok], hour=tod[ok], w=np.real(u[ok] * axis), u=u[ok])))
    o = pd.concat(out)
    rows = []
    for loud, q in o.groupby("loud"):
        _, a = fit(q.u.to_numpy(), q.hour.to_numpy())
        rows.append(dict(group="loud" if loud else "quiet", kind="fit", hour=np.nan, value=abs(a), sem=np.nan, donors=q.donor.nunique(),
                         crest_h=(AXIS_H - np.angle(a) * HOURS) % 24))
        b = np.floor(q.hour / BIN).astype(int) % int(24 / BIN)
        for k in range(int(24 / BIN)):
            d = q[b == k].groupby("donor").w.mean()  # one value per donor, so the error counts donors
            if len(d) >= MIN_N:
                rows.append(dict(group="loud" if loud else "quiet", kind="bin", hour=(k + 0.5) * BIN, value=d.mean(),
                                 sem=d.std(ddof=1) / np.sqrt(len(d)), donors=len(d)))
    r = pd.DataFrame(rows)
    r.to_csv(DATA / "fig2_persons.csv", index=False)
    print(r[r.kind == "fit"].to_string())
    w = pd.read_csv(DATA / "fig2_waves.csv")
    f = w[w.kind == "fit"].set_index("tissue")
    print("timed amplitude against untimed gain, r", np.corrcoef(np.log(f.amplitude), np.log(gain.gain.reindex(f.index)))[0, 1].round(3))
    print(f.crest_h.describe().round(2).to_dict())


if __name__ == "__main__":
    main()
