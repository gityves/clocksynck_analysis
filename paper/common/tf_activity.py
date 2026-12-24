"""Activity of transcription factors in each sample (as MARA / ISMARA): log expression of all genes regressed on what binds their promoters.

    y_gs = level_g + size_s + sum_f B_gf A_fs + noise        B: ChIP-Atlas binding score at the start site, A: activity, ridge

    B = binding("hg38")                         # genes x factors
    A = activity(X.y, B, exclude=...)           # samples x factors, z-scored; X.y: natural-log expression, samples x genes
"""
from __future__ import annotations

import gzip

import numpy as np
import pandas as pd

from common.paths import DATA


def binding(genome: str = "hg38", min_genes: int = 200) -> pd.DataFrame:
    """genes x factors: log(1 + average score), 0 without a peak; factors with at least `min_genes` bound genes."""
    cols = {}
    for f in sorted((DATA / "reference/chipatlas_targets" / genome).glob("*.tsv.gz")):
        with gzip.open(f, "rt") as h:
            t = pd.read_csv(h, sep="\t", header=0, names=["gene", "score"], usecols=[0, 1])
        t["score"] = pd.to_numeric(t.score, errors="coerce")
        cols[f.name.split(".")[0]] = t.dropna().assign(gene=t.gene.astype(str).str.upper().replace({"BMAL1": "ARNTL"})).groupby("gene").score.max()
    B = np.log1p(pd.DataFrame(cols).fillna(0.0))
    return B.loc[:, (B > 0).sum() >= min_genes]


def activity(y: pd.DataFrame, B: pd.DataFrame, exclude=(), labels=None, zscore: bool = True) -> pd.DataFrame:
    """Ridge activities; penalty by generalised cross-validation over all samples together. Genes centred within `labels`."""
    genes = [g for g in y.columns if g in B.index and g not in set(exclude)]
    Y = y[genes].to_numpy(float)
    lab = np.zeros(len(Y), int) if labels is None else pd.factorize(np.asarray(labels))[0]
    Y = Y.copy()
    for v in np.unique(lab):
        Y[lab == v] -= Y[lab == v].mean(0)
    Y -= Y.mean(1, keepdims=True)
    X = B.loc[genes].to_numpy(float)
    X = (X - X.mean(0)) / np.maximum(X.std(0), 1e-9)
    U, d, Vt = np.linalg.svd(X, full_matrices=False)
    P, n, tot = Y @ U, len(genes), np.sum(Y**2)
    grid = np.geomspace(d[-1] ** 2 + 1e-3, 100 * d[0] ** 2, 60)
    gcv = []
    for lam in grid:
        s = d**2 / (d**2 + lam)
        gcv.append((tot - np.sum(P**2 * (2 * s - s**2))) / (n - s.sum()) ** 2)
    lam = grid[int(np.argmin(gcv))]
    A = pd.DataFrame((P * (d / (d**2 + lam))) @ Vt, index=y.index, columns=B.columns)
    A.attrs.update(penalty=float(lam), genes=n)
    return (A - A.mean()) / A.std(ddof=0) if zscore else A
