"""A624: does the map hold? No clock state, no rhythm and no hour is read.

1. Atlas against atlas (different persons, laboratories, chemistry): the same maker for a gene, among the cell types both hold?
2. The bulk itself: the amount of a cell type varies between GTEx donors, and its genes with it. Every cell type is scored by half of its markers; a gene
   that single cells call specific (made `FOLD` times more in one cell type than in any other) and that is no marker in use is regressed on all scores
   together: is the largest coefficient that of its maker?
3. Layers of living skin taken apart by hand (GSE205155: dermis and epidermis of the same biopsies): genes of the keratinocyte stand higher in the epidermis,
   genes of the cell types of the dermis higher in the dermis?
4. Weights of the cell types from one half of the markers against the other half.

    python check_map.py      # ../output/{weights,map_agreement,map_bulk,map_layers,map_weights}.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlases as A  # noqa: E402
import contexts as X  # noqa: E402
import makers as K  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

OUT = HERE.parents[1] / "output"
BINS, NAMES = [1, 2, 3, 5, 10, np.inf], ["1-2", "2-3", "3-5", "5-10", "> 10"]
LOW = 5.0


def fold(L: pd.DataFrame):
    """(cell type of the highest level, its level over the second highest), floor 1 CPM."""
    v = np.sort(L.to_numpy(), 1)
    return L.idxmax(1), pd.Series((v[:, -1] + 1) / (v[:, -2] + 1), index=L.index)


def spelled(y):
    y.columns = [canonical(c) for c in y.columns]
    return y.loc[:, ~y.columns.duplicated()]


def agreement(M):
    rows = []
    for o, m in M.items():
        t = A.ORGANS[o]["gtex"][0]
        for i, a in enumerate(m.atlases):
            for b in m.atlases[i + 1:]:
                k = list(m.tables[a].columns.intersection(m.tables[b].columns))
                if len(k) < 3:
                    continue
                g = m.tables[a].index.intersection(m.tables[b].index).intersection(m.residual[t].index)
                La, Lb = (m.tables[x].loc[g, k] for x in (a, b))
                ok = (La.max(1) >= LOW) & (Lb.max(1) >= LOW)
                La, Lb = La[ok], Lb[ok]
                (ta, fa), (tb, _) = fold(La), fold(Lb)
                chance = float((ta.value_counts(normalize=True) * tb.value_counts(normalize=True)).sum())
                Sa, Sb = (x * m.weight[t][k] for x in (La, Lb))
                Sa, Sb = Sa.div(Sa.sum(1), axis=0), Sb.div(Sb.sum(1), axis=0)
                for n, q in fa.groupby(pd.cut(fa, BINS, right=False, labels=NAMES), observed=True):
                    rows.append(dict(organ=o, a=a, b=b, cell_types=len(k), fold=n, genes=len(q), same=float((ta[q.index] == tb[q.index]).mean()), chance=chance,
                                     share_error=float((Sa.loc[q.index] - Sb.loc[q.index]).abs().sum(1).median() / 2)))
    return pd.DataFrame(rows)


def bulk_check(M, m, least=8, seed=0):
    rows = []
    for o, mp in M.items():
        top, f = fold(mp.level)
        for t in A.ORGANS[o]["gtex"]:
            y = spelled(X.expression(t)[0])
            r = m[m.tissue == t].set_index("donor")
            y, r = y.loc[y.index.intersection(r.index)], r.loc[y.index.intersection(r.index)]
            Q = np.linalg.qr(np.c_[np.ones(len(r)), X.design(r)])[0]
            z = y.to_numpy(float) - Q @ (Q.T @ y.to_numpy(float))
            z = pd.DataFrame(z / z.std(0), columns=y.columns)
            mk = {k: g.intersection(z.columns) for k, g in K.markers(mp.level).items()}
            cells = [k for k, g in mk.items() if len(g) >= least]
            if len(cells) < 3:
                continue
            rng, call = np.random.default_rng(seed), []
            half = {k: rng.permutation(np.asarray(mk[k])) for k in cells}
            genes = z.columns.intersection(mp.level.index[(mp.level.max(1) >= LOW) & ~mp.level.index.str.match(K.SKIP)])
            genes = genes[(f[genes] >= 3) & top[genes].isin(cells)]
            for s in (0, 1):
                used = {k: v[s::2] for k, v in half.items()}
                S = np.stack([z[u].mean(1) for u in used.values()], 1)
                S = (S - S.mean(0)) / S.std(0)
                g = genes.difference(np.concatenate(list(used.values())))
                B = np.linalg.solve(S.T @ S + .05 * len(S) * np.eye(len(cells)), S.T @ z[g].to_numpy())
                call.append(pd.DataFrame(dict(gene=g, call=np.array(cells)[B.argmax(0)])))
            c = pd.concat(call).groupby("gene").call.agg(lambda v: v.iloc[0])
            d = pd.DataFrame(dict(maker=top[c.index], fold=pd.cut(f[c.index], BINS, right=False, labels=NAMES), right=c == top[c.index]))
            for (n, k), v in d.groupby(["fold", "maker"], observed=True):
                rows.append(dict(organ=o, tissue=t, donors=len(z), cell_types=len(cells), fold=n, maker=k, genes=len(v), right=float(v.right.mean())))
    return pd.DataFrame(rows)


def layers(m):
    """Skin taken apart: log2(epidermis / dermis) of genes made by one cell type of the skin."""
    T = {t.name.split("|")[0]: spelled(t.Y.copy()).mean(0) for t in X.human([s for s in X.LIVING if "gse205155" in s[0]], "living")}
    e, d = T["skin_epidermis_gse205155"], T["skin_dermis_gse205155"]
    g = e.index.intersection(d.index).intersection(m.level.index[m.level.max(1) >= LOW])
    r = (e[g] - d[g]) / np.log(2)
    r -= r.median()
    top, f = fold(m.level.loc[g])
    rows = [dict(maker=k, genes=len(v), median_log2_epidermis_over_dermis=float(v.median()), higher_in_epidermis=float((v > 0).mean())) for k, v in r[f >= 5].groupby(top[f >= 5]) if len(v) >= 5]
    return pd.DataFrame(rows).sort_values("median_log2_epidermis_over_dermis")


def half_weights(M, seed=0):
    rows, full = [], K.markers
    try:
        for o, m in M.items():
            t, mk = A.ORGANS[o]["gtex"][0], full(m.level)
            rng = np.random.default_rng(seed)
            order = {k: rng.permutation(np.asarray(g)) for k, g in mk.items()}
            w = []
            for s in (0, 1):
                K.markers = lambda level, s=s: {k: pd.Index(np.sort(v[s::2])) for k, v in order.items()}
                w.append(K.weights(m.level, K.bulk(t))[0])
            rows += [dict(organ=o, tissue=t, cell=k, first=w[0][k], second=w[1][k], markers=len(mk[k])) for k in w[0].index]
    finally:
        K.markers = full
    return pd.DataFrame(rows)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(6)
    OUT.mkdir(exist_ok=True)
    M = K.maps()
    W = pd.concat([pd.DataFrame(dict(organ=o, tissue=t, cell=w.index, weight=w.to_numpy(), markers=m.n_markers[t].reindex(w.index).to_numpy())) for o, m in M.items() for t, w in m.weight.items()])
    W.to_csv(OUT / "weights.csv", index=False)
    pool = lambda v, c, w="genes": float((v[c] * v[w]).sum() / v[w].sum()) if len(v) else np.nan            # noqa: E731
    a = agreement(M)
    a.to_csv(OUT / "map_agreement.csv", index=False)
    print("1. two atlases name the same maker, by fold:", {n: (round(pool(v, "same"), 2), int(v.genes.sum())) for n, v in a.groupby("fold", sort=False)}, "| by chance", round(pool(a, "chance"), 2))
    s = a[a.fold.isin(NAMES[2:])]
    print(s.groupby("organ").apply(lambda v: pd.Series(dict(same=pool(v, "same"), genes=v.genes.sum(), chance=pool(v, "chance"), share_error=pool(v, "share_error")))).round(2).to_string())
    b = bulk_check(M, X.meta())
    b.to_csv(OUT / "map_bulk.csv", index=False)
    print("2. the bulk names the same maker, by fold:", {n: (round(pool(v, "right"), 2), int(v.genes.sum())) for n, v in b.groupby("fold", sort=False)}, "| by chance", round(float((b.genes / b.cell_types).sum() / b.genes.sum()), 2))
    print(b.groupby("tissue").apply(lambda v: pd.Series(dict(right=pool(v, "right"), genes=v.genes.sum(), types=v.cell_types.iloc[0]))).round(2).to_string())
    print(b.groupby("maker").apply(lambda v: pd.Series(dict(right=pool(v, "right"), genes=v.genes.sum(), tissues=v.tissue.nunique()))).round(2).to_string())
    c = layers(M["skin"])
    c.to_csv(OUT / "map_layers.csv", index=False)
    print("3. skin taken apart\n", c.round(2).to_string(index=False))
    h = half_weights(M)
    h.to_csv(OUT / "map_weights.csv", index=False)
    big = h[h[["first", "second"]].max(1) >= .03]
    print("4. weights from two halves of the markers: median ratio of the larger over the smaller", round(float(np.exp(np.abs(np.log(big["first"] / big["second"]))).median()), 2), "| r of the logs", round(float(np.corrcoef(np.log(big["first"]), np.log(big["second"]))[0, 1]), 2), "| cell types", len(big))
    print(W.pivot_table(index="cell", columns="tissue", values="weight").round(2).fillna("").T.to_string())
