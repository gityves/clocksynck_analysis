"""Aggregates drawn in Figure 6 (public data).

data/fig6_rose.csv: angle of each tumour's clock state minus that of the same patient's normal tissue (TCGA, 517 pairs, the
states of A138, centred within cancer and sample type; no rotation applied), as density in 2 h bins, and the same with the
normal tissue of another patient of the same cancer (mean and 95th percentile of 2,000 permutations).
data/fig6_rings.csv: leave-one-gene-out phase rings of the seven cell classes inside tumours (the A447 patients).

    python fig6_rose.py
"""
import warnings

import numpy as np
import pandas as pd

import loaders as L
import rings
from _common import DATA

BINS = 12


def rose():
    t, rng = L.tcga_pairs(), np.random.default_rng(6)
    h = 24 / (2 * np.pi)
    w = np.abs(t.zt) * np.abs(t.zn)

    def density(zn, weights):
        # bins centred on 0, 2, 4 ... h
        d = np.mod(np.angle(t.zt.to_numpy() * np.conj(zn)) * h + 12 / BINS, 24)
        c = np.histogram(d, bins=BINS, range=(0, 24), weights=weights)[0]
        return c / c.sum() * BINS

    zn = t.zn.to_numpy()
    obs, obs_w = density(zn, None), density(zn, w)
    groups = [np.flatnonzero(t.cancer == c) for c in t.cancer.unique()]
    null = []
    for _ in range(2000):
        q = zn.copy()
        for g in groups:
            q[g] = zn[rng.permutation(g)]
        null.append(density(q, None))
    null = np.array(null)
    out = pd.DataFrame(dict(centre_h=np.arange(BINS) * 24 / BINS, density=obs, density_weighted=obs_w, shuffled=null.mean(0), shuffled_q95=np.quantile(null, 0.95, 0)))
    out.to_csv(DATA / "fig6_rose.csv", index=False)
    print(out.round(2).to_string())
    d = np.angle(t.zt * np.conj(t.zn)) * h
    print("within 4 h:", round(float((np.abs(d) < 4).mean()), 3), "(1/3 by chance); per cancer mean angle [h]:",
          {c: round(float(np.angle(np.sum(t.zt[t.cancer == c] * np.conj(t.zn[t.cancer == c]))) * h), 1) for c in t.cancer.unique()})


def class_rings():
    t, out = pd.read_parquet(DATA / "pb14_classes.parquet"), []
    genes = L.clock_genes()
    for k in ("fibroblast", "endothelial", "mural", "myeloid", "T_NK", "B_plasma", "cancer_cells"):
        q = t[t.compartment == k].reset_index(drop=True)
        strata = q.cancer + "|" + q.stratum.astype(str)
        keep = (strata.groupby(strata).transform("size") >= 5).to_numpy()
        z, order, peak = rings.leave_one_out(rings.log_fractions(q[keep], genes), genes, strata=strata[keep].to_numpy(), n_bins=24, kernel_h=2.0, min_n=10)
        out += [dict(unit=k, gene=g, peak_h=p, bin_h=b + 0.5, z=z[i, b], n=int(keep.sum())) for i, (g, p) in enumerate(zip(order, peak)) for b in range(24)]
        print(k, int(keep.sum()), "max |z|", np.nanmax(np.abs(z)).round(2))
    pd.DataFrame(out).to_csv(DATA / "fig6_rings.csv", index=False)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    rose()
    class_rings()
