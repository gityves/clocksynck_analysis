"""Phase rings that are not circular: each clock gene is read against a phase computed from the other clock genes."""
import numpy as np
import pandas as pd

from clocksync.waveform import HOURS, gtex


def log_fractions(table: pd.DataFrame, genes) -> np.ndarray:
    """Centred log expression (samples x genes) of a count table with `depth`, or of a log-scale table without it."""
    if "depth" in table:
        return np.log(np.maximum(table[genes].to_numpy(float), 0.5) / table.depth.to_numpy(float)[:, None])
    return table[genes].to_numpy(float)


def centre(y: np.ndarray, strata=None) -> np.ndarray:
    y = np.asarray(y, float)
    if strata is None:
        return y - np.nanmean(y, 0)
    out = y.copy()
    codes = pd.factorize(pd.Series(strata).astype(str))[0]
    for c in np.unique(codes):
        out[codes == c] -= np.nanmean(y[codes == c], 0)
    return out


def leave_one_out(y: np.ndarray, genes, waveform=None, strata=None, n_bins=24, min_n=5, phase=None, kernel_h=2.0):
    """z-score profiles (genes in the order of their reference peak x phase grid), that gene order and the peaks.

    y : samples x genes, log scale. Per gene the sample's phase is its angle on the clock plane of the OTHER genes
    (least squares on the reference waveform), or `phase` [h] when the phase comes from elsewhere (the person's other
    tissues, a recorded time). Mean z at `n_bins` phases under a circular kernel of SD `kernel_h` hours (0: plain bins);
    grid points with an effective number of samples below `min_n` are NaN."""
    waveform = waveform or gtex()
    order = {g: i for i, g in enumerate(waveform.genes)}
    keep = [j for j, g in enumerate(genes) if g in order and np.nanstd(y[:, j]) > 0]
    genes = [genes[j] for j in keep]
    y = centre(y[:, keep], strata)
    idx = [order[g] for g in genes]
    amp, psi = np.asarray(waveform.amp)[idx], np.asarray(waveform.psi)[idx]
    X = np.column_stack([amp * np.cos(psi), amp * np.sin(psi)])
    z = y / np.nanstd(y, 0)
    grid = 2 * np.pi * (np.arange(n_bins) + 0.5) / n_bins
    out = np.full((len(genes), n_bins), np.nan)
    for j in range(len(genes)):
        if phase is None:
            rest = [i for i in range(len(genes)) if i != j]
            beta = np.linalg.lstsq(X[rest], np.nan_to_num(y[:, rest]).T, rcond=None)[0]
            angle = np.arctan2(beta[1], beta[0])
        else:
            angle = np.asarray(phase, float) / HOURS
        ok = np.isfinite(z[:, j]) & np.isfinite(angle)
        gap = np.angle(np.exp(1j * (grid[:, None] - angle[ok][None, :])))
        w = np.exp(-0.5 * (gap * HOURS / kernel_h) ** 2) if kernel_h else (np.abs(gap) <= np.pi / n_bins).astype(float)
        total = w.sum(1)
        eff = np.divide(total ** 2, (w ** 2).sum(1), out=np.zeros(n_bins), where=total > 0)
        good = eff >= min_n
        out[j, good] = (w @ z[ok, j])[good] / total[good]
    peak = np.mod(psi * HOURS, 24)
    rank = np.argsort(peak)
    return out[rank], [genes[i] for i in rank], peak[rank]
