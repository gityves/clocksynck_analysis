"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03). GTEx: does the template-free volume (noise-corrected clock-gene variance
explained by the host, all 14 genes) track each tissue's timed gene-level rhythm better than clocksync's template
volume z2?

Timed reference: per tissue, gene-centred log fractions regressed on (cos, sin) of the time of death; noise-corrected sum
over genes of the squared coefficients (all 14 genes; template-free), and the same restricted to the waveform plane
(the template's timed volume). Untimed, peripheral host (the paper's): template volume z2 (`Dataset.fit`) and
template-free volume. All as log2 relative to the median tissue. Whole day and 08-18 h.

    gtex_free_volume.py    -> output/gtex_free_volume.csv (aggregates only)
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
sys.path.insert(0, str(ROOT / "paper/results/figure_1/scripts/method"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import cli  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

OUT = HERE.parent / "output"
W = 2 * np.pi / 24


def timed_volumes(y, t, X):
    n, G = y.shape
    Dm = np.column_stack([np.ones(n), np.cos(W * t), np.sin(W * t)])
    B, *_ = np.linalg.lstsq(Dm, y, rcond=None)
    U = B[1:].T
    E = y - Dm @ B
    S = E.T @ E / (n - 3)
    trC = np.trace(np.linalg.inv(Dm.T @ Dm)[1:, 1:])
    Dx = np.column_stack([np.ones(G), X])
    Pin = Dx @ np.linalg.pinv(Dx) - np.ones((G, G)) / G  # waveform plane within gene-centred space
    free = np.sum(U ** 2) - np.trace(S) * trC
    plane = np.sum((Pin @ U) ** 2) - np.trace(Pin @ S @ Pin) * trC
    return free, plane


def free_volume(st, k, hosts):
    host, i, y, w, f, _, Xc, q = st._against_host(k, hosts)
    yc, fc = y - y.mean(0), f - f.mean(0)
    B = np.linalg.solve(fc.T @ fc, fc.T @ yc)
    E = yc - fc @ B
    return (np.trace(B.T @ (fc.T @ fc) @ B) - 2 * np.trace(E.T @ E) / (len(yc) - 3)) / len(yc)


def main():
    ap = cli.parser(__doc__)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B
    import clocksync as cs
    from clocksync._core.plane import log_fraction

    wf = cs.gtex()
    data = B.load(B.working_hours_tissues())
    table = B.clock_table(data)
    tod = B.donor_times(data)
    tissues = sorted(table.compartment.unique())
    per = [t for t in tissues if not t.startswith("Brain -") and t != "Pituitary"]
    rows = []
    for design in ("full", "window"):
        keep = tod.index[in_window(tod)] if design == "window" else tod.index
        tab = table[table.donor.isin(keep)]
        cnt = tab.compartment.value_counts()
        tab = tab[tab.compartment.isin(cnt[cnt >= 20].index)]
        anchors = [t for t in per if t in cnt.index]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ds = cs.Dataset(tab.drop(columns="tod"), anchors=anchors, waveform=wf)
            fit = ds.fit(n_boot=0, gate=False, targets=sorted(tab.compartment.unique())).table
            st = ds.joint()
            for k in sorted(tab.compartment.unique()):
                x = tab[tab.compartment == k]
                y = log_fraction(x[list(wf.genes)].to_numpy(float), x.depth.to_numpy(float))
                y -= y.mean(1, keepdims=True)
                tf, tp = timed_volumes(y, x.tod.to_numpy(float), wf.X)
                rows.append(dict(design=design, tissue=k, n=len(x), timed_free=tf, timed_plane=tp,
                                 z2=fit.loc[k, "z2"] * fit.loc[k, "V"], free=free_volume(st, k, [a for a in anchors if a != k])))
        print(design, "done", flush=True)
    R = pd.DataFrame(rows)
    for c in ("timed_free", "timed_plane", "z2", "free"):
        R[f"log2_{c}"] = R.groupby("design")[c].transform(lambda v: np.log2(np.maximum(v, 1e-6) / np.median(v[v > 0])))
    R.to_csv(OUT / "gtex_free_volume.csv", index=False)
    for d, r in R.groupby("design"):
        ok = (r.timed_free > 0) & (r.free > 0) & (r.z2 > 0)
        r = r[ok]
        print(d, f"{len(r)} tissues | against timed template-free: r(free) {np.corrcoef(r.log2_free, r.log2_timed_free)[0, 1]:.3f}, "
              f"r(z2) {np.corrcoef(r.log2_z2, r.log2_timed_free)[0, 1]:.3f}; median |diff| free "
              f"{np.median(np.abs(r.log2_free - r.log2_timed_free)):.3f}, z2 {np.median(np.abs(r.log2_z2 - r.log2_timed_free)):.3f} | "
              f"z2 against timed plane: r {np.corrcoef(r.log2_z2, r.log2_timed_plane)[0, 1]:.3f}")


if __name__ == "__main__":
    main()
