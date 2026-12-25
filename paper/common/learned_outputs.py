"""Outputs of a tissue read with weights learned in healthy organs (A619).

One complex score per sample says where a tissue's output genes stand in their daily programme (angle: hour, modulus: size), in the convention of
the clock state (`clock_outputs`). The weights are learned in people who died suddenly (GTEx, 23 tissues outside brain, blood and testis): ridge
regression of the clock state of a donor's OTHER organs on the genes of one organ, all tissues in one fit. The state comes from other libraries, so
quality and cell mix of the sample that is read cannot teach the weights. Clock genes, clock-like and responsive genes and all genes within
200 kb of a clock-like gene are left out. A weighting must pass from organs after death to biopsies, on other platforms: the penalty is large
(1 = mean eigenvalue), which matters more than the fit in GTEx itself.

    T = training()                                     # once per process, about 20 s
    genes, W = T.weights(measured)                     # genes x 2, solved again on the genes a cohort measures
    genes, W = T.weights(measured, without=donors)     # for donors of GTEx: learned without them
    y = score(Y, W)                                    # Y: samples x genes, centred within groups

    python -m common.learned_outputs                   # writes near_clock_genes.csv (GENCODE v29)
"""
from __future__ import annotations

import gzip
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from common import clock_outputs as C
from common import gene_link as L
from common.paths import DATA, PAPER

NEAR = Path(__file__).with_name("near_clock_genes.csv")
CLOCKS = set(C.CLOCK_LIKE) | set(C.CLOCK_GENES)
PENALTY, MIN_SHARE = 1.0, 0.6                          # penalty in units of the mean eigenvalue; a gene counts if this share of the tissues measures it


def near_clock_genes(kb: int = 200) -> list[str]:
    """Genes that lie within `kb` of a clock or clock-like gene (they can share its reads or its regulation)."""
    at = {}
    with gzip.open(DATA / "gencode_v29/gencode.v29.basic.annotation.gtf.gz", "rt") as f:
        for line in f:
            v = line.split("\t")
            if len(v) > 8 and v[2] == "gene":
                at.setdefault(re.search('gene_name "([^"]+)"', v[8]).group(1), []).append((v[0], int(v[3]), int(v[4])))
    clock = [p for g in CLOCKS for p in at.get(g, [])]
    return sorted(g for g, q in at.items() if any(a[0] == c[0] and a[1] <= c[2] + kb * 1000 and a[2] >= c[1] - kb * 1000 for a in q for c in clock))


@dataclass
class Training:
    genes: pd.Index
    Z: np.ndarray        # samples x genes, standardised within a tissue, 0 where not measured
    H: np.ndarray        # samples x 2, clock state of the donor's other organs
    person: np.ndarray
    tissue: np.ndarray

    def weights(self, measured, without=(), penalty: float | None = None):
        """(genes used, weights genes x 2) of the ridge regression on the genes in `measured`, without the persons in `without`."""
        g = self.genes.isin(list(measured))
        k = ~np.isin(self.person, list(without))
        z, h = self.Z[np.ix_(k, g)], self.H[k]
        K = (z @ z.T).astype(float)
        a = np.linalg.solve(K + (PENALTY if penalty is None else penalty) * np.trace(K) / len(K) * np.eye(len(K)), h)
        return self.genes[g], (z.T @ a.astype(np.float32)).astype(np.float32)


_T: dict = {}


def training(drop_near: bool = True) -> Training:
    if drop_near in _T:
        return _T[drop_near]
    sys.path.insert(0, str(PAPER / "exploratory/A612_gene_atlas/scripts"))
    import contexts as X
    tissues = [t for t in X.organs(X.meta(), axes=0) if not t.info["tissue"].startswith("Brain")]      # sudden deaths; design: age, sex, ischaemia, RNA quality, death, centre
    out = set(C.EXCLUDED) | (set(pd.read_csv(NEAR).gene) if drop_near else set())
    n = pd.Series(np.concatenate([t.Y.columns for t in tissues])).value_counts()
    genes = pd.Index(sorted(g for g in n.index[n >= MIN_SHARE * len(tissues)] if g not in out))
    Z, H = [], []
    for t in tissues:
        B = L.basis(np.c_[np.ones(len(t.Y)), t.design])
        free = lambda v: v - B @ (B.T @ v)                                                              # noqa: E731
        at = t.Y.columns.get_indexer(genes)
        y = free(t.Y.to_numpy(float)[:, at[at >= 0]])
        z = np.zeros((len(y), len(genes)), np.float32)
        z[:, at >= 0] = y / (y.std(0) + 1e-9)
        Z.append(z)
        H.append(free(L.two(t.states[0][0])))
    who = lambda f: np.concatenate([f(t) for t in tissues])                                             # noqa: E731
    _T[drop_near] = Training(genes, np.vstack(Z), np.vstack(H), who(lambda t: np.asarray(t.person).astype(str)), who(lambda t: np.full(len(t.person), t.info["tissue"])))
    return _T[drop_near]


def score(Y: np.ndarray, W: np.ndarray) -> np.ndarray:
    """Samples x genes (centred within groups) -> one complex score per sample; every gene is brought to unit variance first."""
    s = (Y / (Y.std(0) + 1e-9)) @ W
    return s[:, 0] + 1j * s[:, 1]


if __name__ == "__main__":
    g = near_clock_genes()
    pd.DataFrame(dict(gene=g)).to_csv(NEAR, index=False)
    print(len(g), "genes within 200 kb of", len(CLOCKS), "clock and clock-like genes ->", NEAR.name)
