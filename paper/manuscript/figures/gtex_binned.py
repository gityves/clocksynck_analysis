"""Binned clock-gene expression of GTEx tissues against the recorded hour of death (aggregates only).

Controlled access: per-donor values stay in memory; `binned()` returns one row per (tissue, bin[, gene]) with n >= `min_n`
donors, and `write()` saves those aggregates to `data/`. No per-donor row is returned, printed or written.

    python gtex_binned.py            # writes data/gtex_binned_genes.csv, data/gtex_binned_plane.csv
Illustration of an already scored readout (A270, recorded-time read-out of the clock genes), not a new result.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from common import gtex  # noqa: E402
from rings import log_fractions  # noqa: E402

BIN_H, MIN_N = 3.0, 5


def binned(tissues=None, hardy=gtex.FAST, bin_h=BIN_H, min_n=MIN_N):
    """(genes, plane): aggregates per tissue and `bin_h`-hour bin of the recorded hour of death.

    genes: tissue, gene, bin_h (bin centre), n, log2 (mean centred log2 expression fraction, relative to the tissue mean), sem.
    plane: tissue, bin_h, n, x, y (mean clock-plane coordinates: least-squares fit of the sample's centred log fractions
           on the GTEx waveform, x along cos, y along sin, natural-log units). `rhythm()` gives the per-tissue amplitude.
    """
    limit_threads(1)
    wf = cs.gtex()
    genes = list(wf.genes)
    pb, don = gtex.load(tissues=tissues, hardy=hardy, genes="clock")
    pb = pb.join(don.tod, on="donor")
    X = np.column_stack([np.asarray(wf.amp) * np.cos(np.asarray(wf.psi)), np.asarray(wf.amp) * np.sin(np.asarray(wf.psi))])
    g_rows, p_rows = [], []
    for tis, t in pb.groupby("compartment"):
        y = log_fractions(t, genes)
        y = y - y.mean(0)
        tod = t.tod.to_numpy(float)
        b = np.floor(tod / bin_h).astype(int) % int(24 / bin_h)
        beta = np.linalg.lstsq(X, y.T, rcond=None)[0].T  # samples x 2
        for k in range(int(24 / bin_h)):
            m = b == k
            n = int(m.sum())
            if n < min_n:
                continue
            c = (k + 0.5) * bin_h
            p_rows.append(dict(tissue=tis, bin_h=c, n=n, x=beta[m, 0].mean(), y=beta[m, 1].mean()))
            for j, g in enumerate(genes):
                v = y[m, j] / np.log(2)
                g_rows.append(dict(tissue=tis, gene=g, bin_h=c, n=n, log2=v.mean(), sem=v.std(ddof=1) / np.sqrt(n)))
    return pd.DataFrame(g_rows), pd.DataFrame(p_rows)


def rhythm(tissues=None, hardy=gtex.FAST):
    """Per tissue: donors, amplitude `amp_ref` of the recorded-hour rhythm of the clock plane (units of the reference waveform; 1 = the GTEx waveform) and its peak [h]."""
    limit_threads(1)
    wf = cs.gtex()
    genes = list(wf.genes)
    pb, don = gtex.load(tissues=tissues, hardy=hardy, genes="clock")
    pb = pb.join(don.tod, on="donor")
    X = np.column_stack([np.asarray(wf.amp) * np.cos(np.asarray(wf.psi)), np.asarray(wf.amp) * np.sin(np.asarray(wf.psi))])
    rows = []
    for tis, t in pb.groupby("compartment"):
        y = log_fractions(t, genes)
        y = y - y.mean(0)
        beta = np.linalg.lstsq(X, y.T, rcond=None)[0].T
        z = beta[:, 0] + 1j * beta[:, 1]
        tod = t.tod.to_numpy(float)
        # rhythm of the clock-plane vector with the recorded hour: z(t) = a exp(i (w t - phi)); a = |mean z exp(-i w t)|
        r = np.mean(z * np.exp(-1j * tod / HOURS))
        rows.append(dict(tissue=tis, donors=len(t), amp_ref=abs(r), peak_h=np.mod(-np.angle(r) * HOURS, 24)))
    return pd.DataFrame(rows).set_index("tissue")


def write():
    g, p = binned()
    (HERE / "data").mkdir(exist_ok=True)
    g.to_csv(HERE / "data/gtex_binned_genes.csv", index=False)
    p.to_csv(HERE / "data/gtex_binned_plane.csv", index=False)
    return g, p


if __name__ == "__main__":
    g, p = write()
    print(len(g), "gene rows;", len(p), "plane rows; min bin n", int(p.n.min()), "; tissues", p.tissue.nunique())
