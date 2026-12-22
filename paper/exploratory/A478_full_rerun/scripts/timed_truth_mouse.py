"""Descriptive: change of phase and amplitude between the arms of the A478 mouse rows from the recorded times alone (states regressed on
exp(i w ZT) per arm and compartment), with the human and the mouse reference; relative to the mean of the anchors, as compass reads it.
Output: ../output_mouse_human_reference/timed_truth.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

O = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(O.parents[1]))
import clocksync as cs  # noqa: E402
from clocksync.paired import projector, states  # noqa: E402
from clocksync.waveform import mouse  # noqa: E402
from common import data  # noqa: E402

H, rng, rows = 12 / np.pi, np.random.default_rng(478), []
for study, group, arms, time, anchors, target in (("manella2021", "genotype", ("AlbCre", "BLKO"), "zt", ["WAT", "Lung"], None),
                                                  ("xin2021", "arm", ("NRF", "DRF"), "zt_fold", ["heart", "kidney", "VAT"], None)):
    pb, donors = data.load(study)
    if study == "manella2021":
        donors = donors[donors.feeding == "AL"]
    pb = pb[pb.donor.isin(donors.index)]
    for name, w in (("human", cs.gtex()), ("mouse", mouse())):
        w = w.drop([g for g in w.genes if g not in pb or pb[g].isna().any()])
        S = {}
        for k, x in pb.groupby("compartment"):
            s = states(x, projector(x, w), w, x.depth.to_numpy(float))[0]
            S[k] = (s[:, 0] + 1j * s[:, 1], donors.loc[x.donor, time].to_numpy(float), donors.loc[x.donor, group].to_numpy())

        def fit(z, t):  # turning part of the state: a exp(i w t)
            ok = np.isfinite(t)
            X = np.column_stack([np.ones(ok.sum()), np.exp(1j * t[ok] / H), np.exp(-1j * t[ok] / H)])
            return np.linalg.lstsq(X, z[ok], rcond=None)[0][1]

        def change(draw):
            a = {}
            for k, (z, t, g) in S.items():
                b = [fit(z[i], t[i]) for arm in arms for i in [draw(np.flatnonzero(g == arm))]]
                a[k] = np.log(b[1] / b[0])  # log amplitude ratio + i phase change
            out = {}
            for k in a:
                ref = [a[j] for j in anchors if j != k]
                phase = np.angle(np.exp(1j * (a[k].imag - np.angle(np.mean(np.exp(1j * np.array([r.imag for r in ref])))))))
                out[k] = (phase * H, a[k].real - np.mean([r.real for r in ref]), a[k].real)
            return out

        est = change(lambda i: i)
        boot = [change(lambda i: rng.choice(i, len(i))) for _ in range(1000)]
        for k, (p, r, own) in est.items():
            d = np.array([np.angle(np.exp(1j * (b[k][0] - p) / H)) * H for b in boot]) + p
            e = np.array([b[k][1] for b in boot])
            rows.append(dict(study=study, compartment=k, reference=name, shift_h=p, shift_lo=np.quantile(d, 0.025), shift_hi=np.quantile(d, 0.975),
                             amplitude_ratio=np.exp(r), amp_lo=np.exp(np.quantile(e, 0.025)), amp_hi=np.exp(np.quantile(e, 0.975)), own_ratio=np.exp(own)))
T = pd.DataFrame(rows).sort_values(["study", "compartment", "reference"])
T.to_csv(O / "output_mouse_human_reference/timed_truth.csv", index=False)
print(T.round(2).to_string(index=False))
