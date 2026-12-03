"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03). Does the untimed capture share q = 1 - off_fraction^2
(`gene_loadings(block="off_plane")`, host = the paper's peripheral tissues) measure how much of each GTEx tissue's
clock-gene rhythm the waveform plane captures, as the timed decomposition does?

Timed q: per tissue, gene-centred log fractions regressed on (cos, sin) of the time of death; in-plane share of the gene
loadings, noise-corrected (residual covariance x coefficient covariance), over both axes (whole day) or along the
tangent at 13 h (08-18 h donors). Untimed q from the same donors. 40 tissues of `gtex_benchmark_40`, global waveform.

    gtex_capture.py     -> output/gtex_capture.csv (aggregates only: one row per tissue and design)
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


def timed_q(y, t, X, window):
    """Noise-corrected in-plane share of the timed gene loadings (y: samples x genes, gene-centred per sample)."""
    n, G = y.shape
    Dm = np.column_stack([np.ones(n), np.cos(W * t), np.sin(W * t)])
    B, *_ = np.linalg.lstsq(Dm, y, rcond=None)
    U = B[1:].T  # G x 2
    E = y - Dm @ B
    S = E.T @ E / (n - 3)
    C = np.linalg.inv(Dm.T @ Dm)[1:, 1:]
    Dx = np.column_stack([np.ones(G), X])
    P = np.eye(G) - Dx @ np.linalg.pinv(Dx)  # off-plane projector
    if window:
        tt = np.array([-np.sin(13 * W), np.cos(13 * W)])
        v, cv = U @ tt, tt @ C @ tt
        off2 = (v @ P @ v - np.trace(P @ S @ P) * cv) / (v @ v - np.trace(S) * cv)
    else:
        off2 = (np.sum((P @ U) ** 2) - np.trace(P @ S @ P) * np.trace(C)) / (np.sum(U ** 2) - np.trace(S) * np.trace(C))
    return 1 - float(np.clip(off2, 0, 1))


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
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            st = cs.Dataset(tab.drop(columns="tod"), anchors=[t for t in per if t in cnt.index], waveform=wf).joint()
            for k in sorted(tab.compartment.unique()):
                hosts = [t for t in per if t in cnt.index and t != k]
                _, off = st.gene_loadings(k, hosts=hosts, block="off_plane")
                x = tab[tab.compartment == k]
                y = log_fraction(x[list(wf.genes)].to_numpy(float), x.depth.to_numpy(float))
                y -= y.mean(1, keepdims=True)
                rows.append(dict(design=design, tissue=k, n=len(x), q_untimed=1 - off.off_fraction ** 2, p_off=off.p,
                                 q_timed=timed_q(y, x.tod.to_numpy(float), wf.X, design == "window")))
        print(design, "done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "gtex_capture.csv", index=False)
    for d, r in R.groupby("design"):
        print(d, f"r(untimed, timed) {np.corrcoef(r.q_untimed, r.q_timed)[0, 1]:.2f}; median untimed {r.q_untimed.median():.3f}, "
              f"timed {r.q_timed.median():.3f}; median |diff| {np.median(np.abs(r.q_untimed - r.q_timed)):.3f}; "
              f"min untimed {r.q_untimed.min():.3f}, min timed {r.q_timed.min():.3f}")
    pd.set_option("display.width", 200)
    print(R.pivot(index="tissue", columns="design", values=["q_timed", "q_untimed"]).round(3).to_string())


if __name__ == "__main__":
    main()
