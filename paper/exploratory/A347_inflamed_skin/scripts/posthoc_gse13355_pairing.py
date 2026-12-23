"""POST HOC (2026-12-23): are GSE13355's biopsies paired correctly, and do few patients or one gene carry its offset?

Pairing: each lesional sample is matched to all uninvolved samples of its series on the 300 non-clock genes with the
largest person signal in the OTHER GPL570-type series (paired correlation in GSE30999 and GSE117468, both > 0.6).
Rank of the patient's own uninvolved sample (1 = best).  Influence: offset without each patient (jackknife range) and
without each clock gene.  Output: ../output/posthoc_gse13355/{pairing,drop_gene,influence}.csv (no patient id)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a347 as M  # noqa: E402
import a451 as H  # noqa: E402
from clocksync import paired as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
limit_threads(4)
OUT = M.OUT / "posthoc_gse13355"
D = {**M.pairs_all("psoriasis", M.builder()), **H.pairs_all(H.builder())}
CL = set(M.T.GENES)


def mat(d, genes):
    out = []
    for x in d[:2]:
        v = x[genes].astype(float)
        if d[2]:
            v = np.log((v + .5).div(v.sum(axis=1), axis=0))
        out.append(((v - v.mean()) / v.std(ddof=1)).to_numpy())
    return out


def num(d):
    """Numeric non-clock gene columns present in both arms."""
    bad = CL | set(M.T.META) | {"unit", "condition"}
    return [c for c in d[0].select_dtypes("number").columns.intersection(d[1].columns) if c not in bad]


refs = ["GSE30999", "GSE117468"]
common = set.intersection(*[set(num(D[k])) for k in refs + ["GSE13355"]])
common = sorted(common)
s = []
for k in refs:
    a, b = mat(D[k], common)
    s.append(np.nansum(a * b, 0) / (len(a) - 1))
s = pd.Series(np.min(s, 0), common).sort_values(ascending=False)
pick = list(s.index[:300])
print("weakest reference pair correlation among picked", s.iloc[299].round(2), list(s.index[:12]))
rows, dg, inf = [], [], []
for k, d in D.items():
    have = set(d[0].columns) & set(d[1].columns)
    g = [x for x in pick if x in have]
    a, b = mat(d, g)
    ok = np.isfinite(a).all(0) & np.isfinite(b).all(0)
    C = np.corrcoef(a[:, ok], b[:, ok])[:len(a), len(a):]
    rank = (C >= np.diag(C)[:, None]).sum(1)
    rows.append(dict(series=k, n=len(a), genes=int(ok.sum()), own_best=float((rank == 1).mean()),
                     own_rank_median=float(np.median(rank)), n_rank_above_5=int((rank > 5).sum())))
    p = M.complex_pairs(*d, M.WF14)
    n = len(a)
    z = lambda i: np.angle(M.ccorr_draws(*(x[i] for x in p), np.zeros((1, len(i)), bool))[0]) * P.HOURS  # noqa: E731
    jk = np.array([z(np.delete(np.arange(n), j)) for j in range(n)])
    good = np.flatnonzero(rank <= 5)
    inf.append(dict(series=k, offset=z(np.arange(n)), jack_lo=jk.min(), jack_hi=jk.max(), well_paired=len(good),
                    offset_well_paired=z(good) if len(good) > 5 else np.nan))
    for gene in M.T.GENES:
        q = M.complex_pairs(*d, M.WF14.drop([gene]))
        dg.append(dict(series=k, without=gene, offset=np.angle(M.ccorr_one(q)) * P.HOURS))
for n, t in dict(pairing=rows, influence=inf, drop_gene=dg).items():
    t = pd.DataFrame(t); t.to_csv(OUT / f"{n}.csv", index=False)
    print("\n" + n + "\n" + (t.pivot(index="without", columns="series", values="offset") if n == "drop_gene" and len(t) else t).round(2).to_string())
# pooled offset without one clock gene (stored 14-gene weights of A347 / A451)
w = pd.concat([pd.read_csv(M.OUT / "score/per_series.csv").query("disease == 'psoriasis'").assign(set="discovery"),
               pd.read_csv(M.OUT / "a451/score/per_series.csv").assign(set="heldout")])
w = w[w.readout.astype(str) == "14"]
pg = []
for s_, x in w.groupby("set"):
    for gene in [None] + list(M.WF14.genes):
        wf = M.WF14 if gene is None else M.WF14.drop([gene])
        z_ = sum(r.weight * M.ccorr_one(M.complex_pairs(*D[r.series], wf)) for r in x.itertuples())
        pg.append(dict(set=s_, without=gene or "-", offset=np.angle(z_) * P.HOURS))
pg = pd.DataFrame(pg)
pg.to_csv(OUT / "drop_gene_pooled.csv", index=False)
print(pg.pivot(index="without", columns="set", values="offset").round(3).to_string())
