"""A481 follow-up (BLIND; no association read): power of the A481 statistic when donors are sampled in a daytime window.

The A480 / A481 power notes put the rhythm on the angle of the centred host, which spans the whole circle; real
biopsies span a daytime window. Here each unit gets a clock time t ~ U(window), an internal time t + chronotype
(N(0, 1 h)), a host phase = 1.56 x (internal - window centre) (A477: mean-centred host, 8-18 h GTEx slope) + the
measured error, and the real host radius (permuted). A rhythm A cos(2 pi (internal - peak) / 24) is added to the
permuted real share. Peaks: 3 h (night), 13 h (midday), uniform. Statistic and permutations as registered in A481.

    python window_power.py          -> output/window_power.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import scout as S  # noqa: E402
from a481_power import INFL, perms_blocks  # noqa: E402

WINDOWS = {"10 h (08-18)": (8.0, 18.0), "6 h (09-15)": (9.0, 15.0)}
PEAKS = {"night (03 h)": 3.0, "midday (13 h)": 13.0, "uniform": None}
SLOPE, CHRONO_H, N_REP = 1.56, 1.0, 200


def power(y, radius, blocks, P, window, peak, fold, err_h, rng):
    hits = []
    n = len(y)
    a = np.log2(fold) / 2
    for _ in range(N_REP):
        t_int = rng.uniform(*window, n) + rng.normal(0, CHRONO_H, n)
        pk = rng.uniform(0, 24) if peak is None else peak
        yy = y[rng.permutation(n)] + a * np.cos(2 * np.pi * (t_int - pk) / 24)
        ph = SLOPE * (t_int - np.mean(window)) / S.HOURS + rng.normal(0, err_h / S.HOURS, n)
        z = radius[rng.permutation(n)] * np.exp(1j * ph)
        z = z - pd.Series(z).groupby(blocks).transform("mean").to_numpy()
        v = S.centred(yy, blocks)
        den = np.sqrt(np.sum(v ** 2) * np.sum(abs(z) ** 2))
        obs = abs(np.sum(v * np.conj(z))) / den
        nul = np.abs((v[P] * np.conj(z)[None, :]).sum(1)) / den
        hits.append((np.sum(nul >= obs) + 1) / (S.N_PERM + 1) < 0.05)
    return float(np.mean(hits))


def main():
    wf = S.cs.gtex()
    R1 = pd.read_csv(S.OUT / "r1.csv").set_index("cohort").phase_sd_h
    rows = []
    rng = np.random.default_rng(4812)
    co = S.load(*S.COHORTS["ibdverse_ileum"], wf)
    zf = S.host_z(co["pb"], co["anchors"], wf, co["genes"])
    sh = S.shares(co).reindex(zf.index.astype(str)).dropna()
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    cond = d.ibd_crohn_inflamed.map({"control": "healthy", "case": "inflamed"}).fillna("uninflamed").reindex(sh.index)
    units = {"IBDverse T share": (sh["ileum:T"].to_numpy(), np.abs(zf.reindex(sh.index).to_numpy()), cond.to_numpy(),
                                  R1["ibdverse_ileum"] * INFL)}
    co = S.load(*S.COHORTS["taurus"], wf)
    zf = S.host_z(co["pb"], co["anchors"], wf, co["genes"])
    sh = S.shares(co).reindex(zf.index.astype(str)).dropna()
    st = co["stratum"].rename(index=str).reindex(sh.index)
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    e = (d.patient.astype(str) + "@" + d.timepoint.astype(str)).reindex(sh.index)
    y = pd.Series(S.centred(sh["gut:B_plasma"].to_numpy(), st.to_numpy()), index=sh.index).groupby(e).mean()
    rad = pd.Series(np.abs(zf.reindex(sh.index).to_numpy()), index=sh.index).groupby(e).mean()
    pat = pd.Series(y.index.str.split("@").str[0], index=y.index)
    keep = pat.map(pat.value_counts()) >= 2
    units["TAURUS B / plasma (within patient)"] = (y[keep].to_numpy(), rad[keep].to_numpy(), pat[keep].to_numpy(), 1.657)
    for name, (y, radius, blocks, err) in units.items():
        P = perms_blocks(blocks, rng, S.N_PERM)
        for wl, w in WINDOWS.items():
            for pl, pk in PEAKS.items():
                for fold in (2.0, 2 ** 1.5, 4.0):
                    p = power(y, radius, blocks, P, w, pk, fold, err, rng)
                    rows.append(dict(readout=name, units=len(y), window=wl, peak=pl, fold=fold, error_h=err, power=p))
            S.log(name, wl, "done")
    T = pd.DataFrame(rows)
    T.to_csv(S.OUT / "window_power.csv", index=False)
    pd.set_option("display.width", 250)
    print(T.pivot_table(index=["readout", "window", "peak"], columns="fold", values="power").round(2).to_string())


if __name__ == "__main__":
    main()
