"""A520: how much of living blood's time-of-day signal is leukocyte composition? Registered in
docs/registered_experiments.md (A520; descriptive).

GSE39445 whole blood every ~3 h (26 subjects x 2 sleep protocols). Per gene, cosinor on clock time with block intercepts;
time genes = BH q < 0.05 in the sleep-extension protocol; retained share of each time gene's amplitude after six
leukocyte-subset scores are regressed out within block.

    python a520.py      -> output/{scores.csv, genes.csv.gz, summary.csv, clock_genes.csv, time_from_scores.csv}
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
import clocksync as cs  # noqa: E402

PANELS = {"neutrophil": ["FCGR3B", "CXCR2", "CSF3R", "FPR1", "MNDA"],
          "monocyte": ["CD14", "LYZ", "CSF1R", "FCN1", "VCAN"],
          "t_cell": ["CD3E", "CD3D", "CD2", "LCK", "CD28"],
          "b_cell": ["MS4A1", "CD79A", "CD19", "CD22"],
          "nk": ["GNLY", "NKG7", "KLRD1", "PRF1", "KLRF1"],
          "eosinophil": ["CLC", "IL5RA", "CCR3", "SIGLEC8"]}
W = 2 * np.pi / 24


def builder():
    f = PAPER / "common/datasets/blood_timed_gse39445/build.py"
    spec = importlib.util.spec_from_file_location("blood_build", f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def centre(M: np.ndarray, block: np.ndarray) -> np.ndarray:
    out = M.copy()
    for b in np.unique(block):
        i = block == b
        out[i] -= out[i].mean(0)
    return out


def cosinor(Y: np.ndarray, t: np.ndarray, block: np.ndarray):
    """Y (samples x genes) already centred within block. Returns amplitude, acrophase (h), F p (rhythm vs none)."""
    X = centre(np.column_stack([np.cos(W * t), np.sin(W * t)]), block)
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    fit = X @ beta
    n_blocks = len(np.unique(block))
    df_res = len(t) - n_blocks - 2
    rss = ((Y - fit) ** 2).sum(0)
    ess = (fit ** 2).sum(0)
    F = (ess / 2) / (rss / df_res)
    p = stats.f.sf(F, 2, df_res)
    amp = np.hypot(beta[0], beta[1])
    acro = (np.arctan2(beta[1], beta[0]) / W) % 24
    return amp, acro, p


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def main():
    b = builder()
    G, ob = b.gene_matrix(alias=True)
    OUT.mkdir(parents=True, exist_ok=True)
    protos = sorted(ob.sleepprotocol.unique())
    rows_s, sums, clock_rows, tfs = [], [], [], []
    genes_out = []
    for proto in protos:
        o = ob[ob.sleepprotocol == proto]
        Y = G[o.index].T.to_numpy(float)
        blk = o.block.to_numpy()
        t = o.clock_h.to_numpy(float)
        Yc = centre(Y, blk)
        sdv = Yc.std(0)
        sdv[sdv == 0] = 1
        Z = Yc / sdv
        gi = {g: i for i, g in enumerate(G.index)}
        S = {}
        for name, mk in PANELS.items():
            m = [gi[g] for g in mk if g in gi]
            if len(m) >= 2:
                S[name] = Z[:, m].mean(1)
        Sm = np.column_stack(list(S.values()))
        amp, acro, p = cosinor(Sm, t, blk)
        for k, name in enumerate(S):
            rows_s.append(dict(protocol=proto, score=name, amplitude_sd=amp[k], acrophase_h=acro[k], p=p[k]))
        # clock time from the scores: R^2 of cos and sin (block-centred) on the six scores
        X = centre(np.column_stack([np.cos(W * t), np.sin(W * t)]), blk)
        beta, *_ = np.linalg.lstsq(Sm, X, rcond=None)
        r2 = 1 - ((X - Sm @ beta) ** 2).sum() / (X ** 2).sum()
        tfs.append(dict(protocol=proto, n_samples=len(t), n_blocks=len(np.unique(blk)), r2_time_from_scores=float(r2)))
        # genes: raw and composition-adjusted rhythm
        a0, ph0, p0 = cosinor(Yc, t, blk)
        bS, *_ = np.linalg.lstsq(Sm, Yc, rcond=None)
        Yr = Yc - Sm @ bS
        a1, ph1, p1 = cosinor(Yr, t, blk)
        g = pd.DataFrame(dict(protocol=proto, gene=G.index, amp_raw=a0, acro_raw_h=ph0, p_raw=p0, q_raw=bh(p0),
                              amp_adj=a1, acro_adj_h=ph1, p_adj=p1))
        g["retained"] = g.amp_adj / g.amp_raw
        genes_out.append(g)
    gg = pd.concat(genes_out, ignore_index=True)
    gg.to_csv(OUT / "genes.csv.gz", index=False)
    for proto, g in gg.groupby("protocol"):
        tg = g[g.q_raw < 0.05]
        top = g.nsmallest(200, "p_raw")
        sums.append(dict(protocol=proto, n_genes=len(g), n_time_genes=len(tg),
                         median_retained_time_genes=float(tg.retained.median()) if len(tg) else np.nan,
                         q25=float(tg.retained.quantile(.25)) if len(tg) else np.nan,
                         q75=float(tg.retained.quantile(.75)) if len(tg) else np.nan,
                         median_retained_top200=float(top.retained.median()),
                         share_time_genes_still_q05=float((bh(tg.p_adj) < 0.05).mean()) if len(tg) else np.nan))
        for cg in cs.gtex().genes:
            r = g[g.gene == cg]
            if len(r):
                r = r.iloc[0]
                clock_rows.append(dict(protocol=proto, gene=cg, amp_raw=r.amp_raw, q_raw=r.q_raw, acro_raw_h=r.acro_raw_h,
                                       amp_adj=r.amp_adj, acro_adj_h=r.acro_adj_h, p_adj=r.p_adj, retained=r.retained))
    for name, df in (("scores", rows_s), ("summary", sums), ("clock_genes", clock_rows), ("time_from_scores", tfs)):
        pd.DataFrame(df).to_csv(OUT / f"{name}.csv", index=False)
        print(pd.DataFrame(df).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
