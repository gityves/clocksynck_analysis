"""A612, choice of the estimator before scoring (exchanged states, planted programmes; no real link is read): how many main axes to remove and how to
weight the genes. A programme is learned in four fifths of the donors and read in the last fifth; signal = mean / SD of that reading over runs.
Here design and axes are taken out of all donors at once: without a rhythm the reading is then not 0 on average ("none"), because what is taken out
ties the noise of the donors together. `common/gene_link.Yardstick` therefore learns them without the donors it reads.

    python design.py       # ../output/design.csv
"""
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
import power612 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT, Z = HERE.parents[1] / "output", {}
TISSUES = ["Skin - Sun Exposed (Lower leg)", "Heart - Left Ventricle", "Lung", "Liver", "Brain - Cortex", "Nerve - Tibial", "Adrenal Gland"]
RULES = ["all genes", "p<.1", "p<.03", "p<.01", "p<.003", "weights"]


def eb_weights(z2):
    """Probability that a gene has a rhythm, from |z|^2 (2 df): mixture of the null, its scale free (genes move together), and a wider part."""
    x = np.sort(z2)
    scale = np.median(x) / 1.386                                                       # empirical null: median of chi2 with 2 df
    u, pi, a = z2 / scale, .05, 4.0
    for _ in range(100):
        f0, f1 = np.exp(-u / 2) / 2, np.exp(-u / (2 * a)) / (2 * a)
        r = pi * f1 / (pi * f1 + (1 - pi) * f0)
        pi, a = np.clip(r.mean(), 1e-4, .5), max(np.sum(r * u) / max(r.sum(), 1e-9) / 2, 1.5)
    return r * (1 - 1 / a)


def read(y, h, rng, folds=5):
    """Cross-fitted readings, one per rule: sum over donors left out of h . (score of the donor)."""
    n, out = len(y), dict.fromkeys(RULES, 0.0)
    f = rng.permutation(n) % folds
    v = (y**2).sum(0) / n
    for k in range(folds):
        a, b = f != k, f == k
        ha = h[a] - h[a].mean(0)
        S = ha.T @ ha
        beta = np.linalg.solve(S, ha.T @ y[a])
        z2 = np.einsum("ag,ab,bg->g", beta, S, beta) / v
        p = np.exp(-z2 / 2)
        hb = h[b] - h[b].mean(0)
        moved = np.sum((hb.T @ y[b]) * beta, 0) / v
        for r in RULES:
            w = 1.0 if r == "all genes" else eb_weights(z2) if r == "weights" else p < float(r[2:])
            out[r] += np.sum(w * moved)
    return out


def one(arg):
    t, axes, seed = arg
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([6121, seed, axes])
    c, tissue = Z[t, axes]
    genes = [g for g in c.genes if g not in C.EXCLUDED]
    (true, h, _), = W.exchange([tissue], rng)
    y = c.y[:, c.genes.get_indexer(genes)].astype(float)
    amp = Z["amp"][0].get(c.organ, Z["amp"][1])
    rows = []
    for size in (0, 1, 2):                                                             # none, half of A100, A100
        b = np.zeros((2, len(genes)))
        i, hour = rng.choice(len(genes), 450, replace=False), rng.uniform(0, 2 * np.pi, 450)
        b[:, i] = size * amp * np.exp(rng.normal(0, .35, 450)) * np.stack([np.cos(hour), np.sin(hour)])
        ys = y + c.project(true) @ b / np.sqrt(np.trace(np.cov(true.T)))
        rows += [dict(tissue=t, axes=axes, size=size / 2, rule=r, seed=seed, value=v) for r, v in read(ys, c.project(h), rng).items()]
    return rows


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(8)
    m = X.meta()
    B = X.Body("sudden", m)
    Z["amp"] = W.amplitudes()
    AX = (0, 10, 20, 30, 45)
    for t in TISSUES:
        for a in AX:
            tissue = X.organ_tissue(B, t, a)
            Z[t, a] = L.Context(tissue, None, C.EXCLUDED), tissue
    limit_threads(1)
    with mp.get_context("fork").Pool(12) as pool:
        R = pd.DataFrame([r for x in pool.imap_unordered(one, [(t, a, s) for t in TISSUES for a in AX for s in range(60)], chunksize=5) for r in x])
    g = R.groupby(["tissue", "axes", "rule", "size"]).value.agg(["mean", "std"]).unstack("size")
    Q = pd.DataFrame({f"signal at {s} x A100": (g["mean"][s] - g["mean"][0.0]) / g["std"][s] for s in (.5, 1.0)} | {"none": g["mean"][0.0] / g["std"][0.0]}).reset_index()
    Q.to_csv(OUT / "design.csv", index=False)
    pd.set_option("display.width", 200)
    for s in (.5, 1.0):
        print(f"\nsignal (mean / SD) at {s} x A100, mean over tissues"); print(Q.pivot_table(index="axes", columns="rule", values=f"signal at {s} x A100")[RULES].round(2))
    print("\nper tissue, 1.0 x A100, rule 'weights'"); print(Q[Q.rule == "weights"].pivot_table(index="tissue", columns="axes", values="signal at 1.0 x A100").round(2))
    print("\nper tissue, 1.0 x A100, rule 'p<.01'"); print(Q[Q.rule == "p<.01"].pivot_table(index="tissue", columns="axes", values="signal at 1.0 x A100").round(2))
    print("without a rhythm, mean / SD (should be near 0):", Q["none"].describe()[["min", "50%", "max"]].round(2).to_dict())
