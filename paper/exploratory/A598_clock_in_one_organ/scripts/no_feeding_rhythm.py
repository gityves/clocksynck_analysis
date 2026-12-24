"""A581 (H581.4) read again, POST HOC (2026-12-24): there, the outputs were the genes daily in the night-fed arm of the same mice, which makes that arm's
swing look larger than it is. Here the outputs were learned in other mice (Deota 2023): liver, wild type, fed around the clock against night-fed.

    python no_feeding_rhythm.py      # ../output/posthoc_no_feeding_rhythm.csv
"""
import a598 as S  # sets the paths
import mouse as MM
import numpy as np
import pandas as pd

import timed as T
from clocksync.waveform import mouse as mouse_waveform
from common import clock_outputs as C


def amplitudes(X, d, arms, own, shared):
    rng, out = np.random.default_rng([S.SEED, 7]), {}
    sets = [C.restrict(mouse_waveform(), X.level.index), C.restrict(shared, X.level.index), C.restrict(own, X.level.index)]
    arm, hour = d.arm.to_numpy(), d.zt.to_numpy(float)
    Z = np.array([C._set_terms(X, v, arm)[0] for v in sets]).T
    for a in arms:
        k = np.flatnonzero(arm == a)
        h, F = T._row(hour[k])
        r = Z[k] - F @ Z[k]
        i = rng.integers(0, len(k), size=(S.N_BOOT, len(k)))
        out[a] = h @ Z[k], h @ Z[k] + np.einsum("j,ijs->is", h, r[i]) * np.sqrt(len(k) / (len(k) - 3))
    return out


def main():
    own, shared = S.layers()
    rows = []
    X, d = MM.load("greenwell", "liver")
    data = {"Greenwell 2019": (X, d, [("arrhythmic", "night_restricted"), ("arrhythmic", "ad_libitum"), ("ad_libitum", "night_restricted")])}
    x, m, kind = S.M.expression("mouse", "GSE301899_liver")
    data["GSE301899"] = (S.expression(x, kind, None), m.assign(zt=pd.to_numeric(m.zt)), [("WT_arrhythmicfed", "WT_nightfed"), ("WT_arrhythmicfed", "WT_adlib"), ("WT_adlib", "WT_nightfed")])
    for study, (X, d, pairs) in data.items():
        have = set(d.arm)
        pairs = [p for p in pairs if set(p) <= have]
        R = amplitudes(X, d, sorted({a for p in pairs for a in p}), own["Liver"], shared)
        for a, b in pairs:
            q, bq = R[a][0] / R[b][0], R[a][1] / R[b][1]
            for j, what in enumerate(("clock", "shared outputs", "own outputs")):
                k, bk = abs(q[j]) / (abs(q[0]) if j else 1), np.abs(bq[:, j]) / (np.abs(bq[:, 0]) if j else 1)
                rows.append(dict(study=study, arm=a, against=b, what=what, kept=abs(q[j]), lo=np.quantile(np.abs(bq[:, j]), .025), hi=np.quantile(np.abs(bq[:, j]), .975), shift_h=float(T.hours_of(q[j])),
                                 over_clock=k, over_lo=np.quantile(bk, .025), over_hi=np.quantile(bk, .975)))
        if not pairs:
            print(study, "arms", have)
    Q = pd.DataFrame(rows)
    Q.to_csv(S.OUT / "posthoc_no_feeding_rhythm.csv", index=False)
    print(Q.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
