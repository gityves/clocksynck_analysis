"""Release mouse waveform for `clocksync` (user, 2026-12-03: "one human one mouse"; fit on the timed raw-count mouse
data on disk). DESCRIPTIVE, NOT a paper result: no paper readout changes (mouse results stay on their registered
waveforms); it is not the mouse default of `compass` until validated (a registered check, as A41 / A406).

Data (raw counts, known time): Deota 2023 (ad libitum arm only, ZT, peripheral tissues), Wolff 2023 (CT, 6 tissues x 3
ages), Manella 2021 (Alb-Cre controls, ad libitum, ZT). `clocksync.waveform.fit_waveform` on log fractions
log((count + 0.5) / depth) of the 14 genes, hours = ZT / CT, group = study x tissue (x age), as A406 fitted E / E2.

Checks: leave one study out (median |acrophase difference| and SD of log amplitude ratio between the full fit and each
leave-out fit), against the same distances between the mouse fit and the human GTEx waveform.

    python mouse_waveform.py
Outputs: ../output/mouse_waveform/{waveform.csv, loso.csv}; clocksync/src/clocksync/data/mouse_waveform.npz
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "common" / "datasets" / "mouse_ageing_deota"))
import clocksync as cs  # noqa: E402
from clocksync.waveform import HOURS, fit_waveform  # noqa: E402
from common.data import load  # noqa: E402

OUT = HERE.parent / "output" / "mouse_waveform"
NPZ = PAPER.parent / "clocksync" / "src" / "clocksync" / "data" / "mouse_waveform.npz"
GENES = list(cs.gtex().genes)
BRAIN = {"SCN", "Arcuate", "DMH", "Hypothalamus", "DG", "Amygdala", "hypothalamus"}


def samples():
    import build as deota  # noqa: E402
    pb, d = deota.build()
    d.index = d.index.astype(str)
    pb = pb[pb.donor.astype(str).map(d.arm).astype(str).str.lower().str.startswith("al") & ~pb.compartment.isin(BRAIN)]
    rows = [pb.assign(study="deota", hours=pb.donor.astype(str).map(d.zt).astype(float),
                      group="deota:" + pb.compartment)]
    pw, dw = load("mouse_ageing_wolff")
    pw = pw[~pw.compartment.isin(BRAIN)]
    dw.index = dw.index.astype(str)
    rows.append(pw.assign(study="wolff", hours=pw.donor.astype(str).map(dw.ct).astype(float),
                          group="wolff:" + pw.compartment + ":" + pw.donor.astype(str).map(dw.age).astype(str)))
    pm, dm = load("manella2021")
    dm.index = dm.index.astype(str)
    keep = pm.donor.astype(str).map(dm.genotype).astype(str).str.contains("AlbCre|control", case=False) & \
        (pm.donor.astype(str).map(dm.feeding).astype(str) == "AL")
    pm = pm[keep]
    rows.append(pm.assign(study="manella", hours=pm.donor.astype(str).map(dm.zt).astype(float),
                          group="manella:" + pm.compartment))
    t = pd.concat(rows, ignore_index=True)
    return t[np.isfinite(t.hours)]


def fit(t, name):
    y = np.log((t[GENES].to_numpy(float) + 0.5) / t.depth.to_numpy(float)[:, None])
    return fit_waveform(y, t.hours.to_numpy(), GENES, t.group.to_numpy(), name=name)


def distance(a, b) -> dict:
    dphi = np.angle(np.exp(1j * (a.psi - b.psi)))
    dphi -= np.angle(np.mean(np.exp(1j * dphi)))  # a common phase offset (ZT vs clock time) is not a shape change
    lr = np.log(a.amp / b.amp)
    return dict(median_abs_acrophase_h=float(np.median(np.abs(dphi)) * HOURS), sd_log_amp=float(np.std(lr - lr.mean())))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t = samples()
    print(t.groupby("study").agg(samples=("depth", "size"), groups=("group", "nunique")).to_string(), flush=True)
    full = fit(t, "mouse")
    rows = [dict(fit="human GTEx global", **distance(full, cs.gtex()))]
    for s in t.study.unique():
        rows.append(dict(fit=f"without {s}", **distance(full, fit(t[t.study != s], f"mouse-{s}"))))
        rows.append(dict(fit=f"{s} alone", **distance(full, fit(t[t.study == s], s))))
    pd.DataFrame(rows).to_csv(OUT / "loso.csv", index=False)
    full.table().to_csv(OUT / "waveform.csv")
    y = np.log((t[GENES].to_numpy(float) + 0.5) / t.depth.to_numpy(float)[:, None])
    index = {"0": dict(key="mouse", n=int(len(t)), studies=sorted(t.study.unique()), frame="ZT / CT (h)")}
    np.savez(NPZ, genes=np.array(GENES), index=json.dumps(index), **{"0_amp": full.amp, "0_psi": full.psi,
             "0_m": full.mesor if full.mesor is not None else y.mean(0)})
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print(full.table().round(3).to_string())


if __name__ == "__main__":
    main()
