"""A572, POST HOC (user question on the fetal organs): is an undecided shuffle in small blocks a weak clock or a weak test?

(1) Fetal units: block sizes, share of the clock genes' variance in the most variable block, T of the shuffles.
(2) Timed GTEx tissues cut to the same block sizes (random donors, centred within blocks): how often each p is < 0.05.
    python fetal_blocks.py   # output/fetal_{shuffle,design}.csv (aggregates only)
"""
import warnings

import a572 as M
import numpy as np
import pandas as pd
from joblib import Parallel, delayed

A, UNITS = M.A, {}


def keep(name, group, X14, Xref, depth, strata, n_boot, rng, residual=None, y14=None):
    y, codes = A.centre(y14, strata)
    raw = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
    a = A.offset_from(Xref, depth, raw.mean(0), strata, residual)[0]
    UNITS[name] = (A.centre(y - a[:, None], strata)[0], codes)


def mimic(tissue, k, designs, reps):
    from common import gtex
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    pb, _ = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
    ref = [c for c in pb.columns if c not in A.META and c not in A.GENES]
    raw = np.log(np.maximum(pb[A.GENES].to_numpy(float), 0.5) / pb.depth.to_numpy(float)[:, None])
    y = raw - A.offset_from(pb[ref], pb.depth, raw.mean(0), np.zeros(len(pb)))[0][:, None]
    rows = []
    for (name, codes), r in ((d, r) for d in designs.items() for r in range(reps)):
        for block, c in (("blocks", codes), ("one block", np.zeros(len(codes), int))):
            rng = np.random.default_rng([5722, k, len(codes), r])
            q = A.centre(y[rng.choice(len(y), len(codes), replace=False)], c)[0]
            rows.append(dict(tissue=tissue, design=name, layout=block, **M.read(q, c, rng, 99)))
    return rows


if __name__ == "__main__":
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    A.unit = keep
    for _ in A.fetal(0, np.random.default_rng(0)):
        pass
    rows = []
    for name, (y, codes) in UNITS.items():
        rng, f = np.random.default_rng(5723), len(y) - len(np.unique(codes))
        T = M.T_of(y.T @ y / f, f)[0][0]
        s = np.stack([M.unlink(y, codes, rng) for _ in range(499)])
        t = M.T_of(np.swapaxes(s, 1, 2) @ s / f, f)[0]
        v = pd.Series((y ** 2).sum(1)).groupby(codes).sum()
        rows.append(dict(unit=name, n=len(y), sizes=" ".join(map(str, np.bincount(codes))), top_block_variance=v.max() / v.sum(), top_block_samples=np.bincount(codes)[v.idxmax()] / len(y),
                         T=T, shuffle_median=np.median(t), shuffle_q95=np.quantile(t, .95), p_shuffle=(1 + (t >= T).sum()) / 500))
    d = pd.DataFrame(rows)
    d.to_csv(M.OUT / "fetal_shuffle.csv", index=False)
    print(d.round(3).to_string(), flush=True)
    designs = {k: UNITS[k][1] for k in ("adrenal_all", "cortex", "liver")}
    names = ["Adrenal Gland", "Lung", "Liver", "Skin - Sun Exposed (Lower leg)", "Brain - Hypothalamus", "Brain - Hippocampus", "Brain - Spinal cord (cervical c-1)", "Brain - Cortex"]
    m = pd.DataFrame(sum(Parallel(4)(delayed(mimic)(t, k, designs, 10) for k, t in enumerate(names)), []))
    m = M.calls(m)
    m.to_csv(M.OUT / "fetal_design.csv", index=False)
    m["brain"] = m.tissue.str.startswith("Brain")
    print(m.assign(shuffle=m.p_shuffle < .05, rival=m.p_rival < .05, clock=m.V3 == "clock", no=m.V3 == "not a clock").groupby(["design", "layout", "brain"])[["shuffle", "rival", "clock", "no", "T"]].mean().round(2).to_string())
