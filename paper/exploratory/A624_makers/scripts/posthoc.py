"""A624, checks made after the scoring (post hoc): do the calls stand on the definition of a cell type's own genes, on one organ, on too few exchanges?

    python posthoc.py [--jobs 6]      # ../output/posthoc_{amounts,strict,organs,pairs}.csv
"""
import argparse
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a624 as S  # noqa: E402
import daily as D  # noqa: E402
import power624 as Q  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

Z, OUT, log = S.Z, S.OUT, S.log


def strict(A, share=.9, times=5.0, both=True):
    """own[tissue] with a harder rule: share >= 0.9, >= 5 times any other cell type, and (where two atlases hold the gene) all atlases name the same maker."""
    out = {}
    for t in A.own:
        m, s = A.maps[D.MAP_ORGAN[t]], A.share[t]
        lv = np.sort(m.level.loc[s.index].to_numpy(), 1)
        top = s.idxmax(1)
        ok = (s.max(1) >= share) & ((lv[:, -1] + 1) / (lv[:, -2] + 1) >= times) & A.own[t].notna()
        for x in m.atlases if both else ():
            L = m.tables[x].reindex(s.index)
            k = [c for c in L if c in m.weight[t]]
            p = L[k].fillna(0) * m.weight[t][k]
            there = top.isin(k) & (p.sum(1) > 0)
            ok &= ~there | (p.idxmax(1) == top)
        out[t] = A.own[t].where(ok)
    return out


def without_organ(o):
    limit_threads(1)
    P, t = Z["P"], Z["table"]
    k = np.array([x != o for x in P.organ])
    r = D.components(t[k[t.a.to_numpy()] & k[t.b.to_numpy()]])
    return dict(without=o, **{x: r[x] for x in ("C", "G", "R", "C_se_genes", "rows")})


def pairs(P, t):
    """Per pair of organs: share kept and overlap of the makers, weighted over the daily genes."""
    t, r, w = D.ratios(t)
    organ = np.array(P.organ)
    q = pd.DataFrame(dict(a=organ[t.a.to_numpy()], b=organ[t.b.to_numpy()], wr=w * r, wo=w * t.o.to_numpy(float), w=w))
    s = q.groupby(["a", "b"]).sum()
    return pd.DataFrame(dict(kept=s.wr / s.w, overlap=s.wo / s.w, weight=s.w)).reset_index()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    Z.update(Q.setup(), stat="few", dry=None)
    P, A, ctx = Z["P"], Z["A"], mp.get_context("fork")
    log("ready")
    # amounts of the cell types against the body's clock, enough exchanges for 138 tests
    am = S.amounts(None, 20000)
    am.to_csv(OUT / "posthoc_amounts.csv", index=False)
    log("amounts, q < 0.05:", int((am.q < .05).sum()), "of", len(am), "\n", am.sort_values("p").head(10).round(5).to_string(index=False))
    # H624.2 with a harder rule for own genes
    P2 = D.Panel(P.t, A, amounts=True)
    keep, A.own = A.own, strict(A)
    U = D.units(P2)
    A.own = keep
    Z.update(P=P2, U=U)
    R = []
    for kind in ("body", "hour"):
        with ctx.Pool(a.jobs) as pool:
            t, u = S.supporting(pool, kind, 4000)
        R.append(t.assign(genes=[sum(len(j) for _, k, j in U if D.ONE_NAME.get(k, k) == c) for c in D.SUPPORT], units_called=int((u.q < .05).sum()), units_all=len(u)))
        log("strict own genes,", kind, "\n", R[-1].round(4).to_string(index=False))
    pd.concat(R).to_csv(OUT / "posthoc_strict.csv", index=False)
    # H624.3 without each organ, and between pairs of organs
    Z.update(P=P, U=D.units(P), Kp=D.Kept(P))
    S.states(P, "body")
    Z["table"] = Z["Kp"].table()
    with ctx.Pool(a.jobs) as pool:
        o = pd.DataFrame(pool.map(without_organ, sorted(set(P.organ))))
    o.to_csv(OUT / "posthoc_organs.csv", index=False)
    log("without each organ\n", o.round(3).to_string(index=False))
    q = pairs(P, Z["table"])
    q.to_csv(OUT / "posthoc_pairs.csv", index=False)
    log("pairs of organs\n", q.sort_values("kept", ascending=False).head(12).round(2).to_string(index=False), "\n", q.sort_values("kept").head(8).round(2).to_string(index=False),
        "\ncorrelation of kept with overlap over pairs:", round(float(np.corrcoef(q.kept, q.overlap)[0, 1]), 2), "Spearman", round(float(q.kept.corr(q.overlap, method="spearman")), 2), "pairs", len(q))
    log("done")
