"""A624, scoring: who makes the daily genes of human organs, and is the day of a gene set by the gene, by the cell type that makes it, or by the organ?

    python a624.py [--jobs 6] [--dry]      # ../output/{mixture,support,units,parts,kept,labels,amounts}.csv, a624_cache/genes_by_maker.parquet
                                           # --dry: states exchanged between donors, to try the code (../output/dry)
"""
import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

import atlases as AT  # noqa: E402
import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import makers as K  # noqa: E402
import power624 as Q  # noqa: E402
import power612 as W  # noqa: E402
from atlas import hours  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output"
Z, T0 = {}, time.time()
log = lambda *a: print(f"{time.time() - T0:.0f} s:", *a, flush=True)                   # noqa: E731


def states(P, kind):
    """What is set in the panel: the body's clock or the recorded hour (memory only)."""
    if kind == "hour":
        return P.set([L.two(t.states[1][0]) for t in P.t] if Z["dry"] is None else Z["dry_hour"], exact=True)
    return P.set(Z["dry"])


def _null(job):
    kind, seed, n = job
    limit_threads(1)
    P, U, rng = Z["P"], Z["U"], np.random.default_rng([6245, seed])
    need = {i: np.unique(np.concatenate([j for a, _, j in U if a == i])) for i in {u[0] for u in U}}
    out = np.empty((n, len(U)))
    for r in range(n):
        ex, chi = W.exchange(P.t, rng), {}
        for i, j in need.items():
            h = P.c[i].project(ex[i][1] if kind == "body" else L.two(ex[i][2]))
            y = P.y[i][:, j]
            c, hh = h.T @ y, h.T @ h
            fit = np.einsum("ag,ab,bg->g", c, np.linalg.inv(hh), c)
            chi[i] = pd.Series(fit / ((y**2).sum(0) - fit) * max(P.c[i].q.sum() - 2, 1), index=j)
        out[r] = [D.STAT[Z["stat"]](chi[i][j].to_numpy()) for i, _, j in U]
    return out


def supporting(pool, kind, n):
    P, U = Z["P"], Z["U"]
    states(P, kind)
    null = np.concatenate(pool.map(_null, [(kind, s, n // 40) for s in range(40)]))
    z, p, a, pa = Q.support(P, U, None, len(null), Z["stat"], {Z["stat"]: null})
    test = pd.DataFrame(dict(reading=kind, cell=D.SUPPORT, z=a.to_numpy(), p=pa, holm=Q.holm_(pa), organs=[len({P.organ[i] for i, k, _ in U if D.ONE_NAME.get(k, k) == c}) for c in D.SUPPORT], units=[sum(D.ONE_NAME.get(k, k) == c for _, k, _ in U) for c in D.SUPPORT]))
    u = pd.DataFrame(dict(reading=kind, tissue=[P.names[i] for i, *_ in U], organ=[P.organ[i] for i, *_ in U], cell=[k for _, k, _ in U], donors=[len(P.person[i]) for i, *_ in U], genes=[len(j) for *_, j in U], z=z, p=p))
    u["q"] = multipletests(u.p, method="fdr_bh")[1]
    return test, pd.concat([u, D.size(P, U)], axis=1)


def _size(g):
    limit_threads(1)
    return D.size(Z["P"], Z["U"], Z["P"].cells(without=g))


def _parts(g):
    limit_threads(1)
    return D.components(Z["Kp"].table(without=g))


def parts(pool, name):
    full, j = D.components(Z["Kp"].table()), pd.DataFrame(pool.map(_parts, range(Z["P"].n_groups)))
    se = Q.error(full, j)
    return pd.DataFrame([dict(reading=name, part={"G": "gene", "C": "cell type", "R": "organ"}[k], value=full[k], se=se[k], se_genes=full[k + "_se_genes"], lo=full[k] - 1.96 * se[k], hi=full[k] + 1.96 * se[k], lo_one_sided=full[k] - 1.645 * se[k],
                              kept=full["kept"], mean_overlap=full["mean_overlap"], rows=full["rows"], genes=full["genes"]) for k in "GCR"])


CUTS, CUT_NAMES = [-1, .1, .3, .5, .7, 1.01], ["< 0.1", "0.1-0.3", "0.3-0.5", "0.5-0.7", "> 0.7"]


def kept_by(t):
    """Share of a gene's rhythm in organ a that is found in organ b (weighted means, no gene or pair effects): by overlap of the makers; and by the kind of cell
    that makes at least 0.6 of the mRNA in a, where the same kind does so in b, and where other cells make it in b (overlap < 0.1)."""
    P = Z["P"]
    t, r, w = D.ratios(t)
    who = [np.where(s.max(1).fillna(0) >= .6, s.fillna(0).idxmax(1), "") for s in (P.atlas.common[n].reindex(P.genes[i]) for i, n in enumerate(P.names))]
    at = [pd.Series(v, index=P.pos[i]) for i, v in enumerate(who)]
    a, b, g = np.empty(len(t), object), np.empty(len(t), object), t.gene.to_numpy()
    for i in range(len(P.names)):
        j, k = (t.a == i).to_numpy(), (t.b == i).to_numpy()
        a[j], b[k] = at[i].reindex(g[j]).to_numpy(), at[i].reindex(g[k]).to_numpy()
    o = t.o.to_numpy()
    kinds = pd.concat([pd.DataFrame(dict(by="overlap", what=pd.cut(o, CUTS, labels=CUT_NAMES).astype(str), wr=w * r, w=w, g=g)),
                       pd.DataFrame(dict(by="same cells in both", what=np.where((a == b) & (a != ""), a, "-"), wr=w * r, w=w, g=g)),
                       pd.DataFrame(dict(by="made there by other cells", what=np.where((o < .1) & (a != ""), a, "-"), wr=w * r, w=w, g=g))])
    s = kinds[kinds.what != "-"].groupby(["by", "what"])
    return (s.wr.sum() / s.w.sum()).rename("kept").to_frame().assign(rows=s.size(), genes=s.g.nunique())


def _kept(g):
    limit_threads(1)
    return kept_by(Z["Kp"].table(without=g))


def _labels(seed):
    """C with the makers exchanged between genes of one level and one top share, tissue by tissue."""
    limit_threads(1)
    P, t, rng, common = Z["P"], Z["table"], np.random.default_rng([6246, seed]), {}
    for i, n in enumerate(P.names):
        s = P.atlas.common[n].reindex(P.genes[i]).dropna()
        lev = P.atlas.maps[D.MAP_ORGAN[n]].level.reindex(s.index).max(1)
        b = ((lev.rank(pct=True) * 10).astype(int) * 10 + (s.max(1) * 5).astype(int)).to_numpy()
        o, to = (np.lexsort((rng.random(len(b)), b)) for _ in range(2))
        q = np.empty(s.shape, np.float32)
        q[o] = s.to_numpy(np.float32)[to]
        common[n] = pd.DataFrame(q, index=s.index, columns=s.columns)
    o, own = D.overlap_rows(t, D.dense(P, common), Z["where"])
    return D.components(t.assign(o=o, o_self=own))["C"]


def halves():
    """Two maps from atlases that share none (organs with one atlas: the same in both), for the error of the map."""
    first, second = {}, {}
    for o in AT.ORGANS:
        a = AT.there(o)
        first[o], second[o] = (a[::2], a[1::2]) if len(a) > 1 else (a, a)
    return [D.Atlas(K.maps(use=u)) for u in (first, second)]


def without_map_error(P, t):
    """Sensitivity, not registered: C where the overlap from one half of the atlases is the instrument of the overlap from the other half (errors of the two maps
    are independent), both ways round; genes known to both halves in both tissues. `C_*`: each half as it stands, and the full map on the same rows."""
    H, a, b, g = halves(), t.a.to_numpy(), t.b.to_numpy(), t.gene.to_numpy()
    know = np.ones(len(t), bool)
    for h in H:
        k = np.stack([P.all.isin(h.common[n].index) for n in P.names])
        know &= k[a, g] & k[b, g]
    t = t[know].reset_index(drop=True)
    at = t.groupby(["a", "b"]).indices
    o = [D.overlap_rows(t, D.dense(P, h.common), at) for h in H]
    out = [D.components(t.assign(o=x[0], o_self=x[1], o2=y[0]), second="o2") for x, y in (o, o[::-1])]
    plain = [D.components(t.assign(o=x[0], o_self=x[1])) for x in o]
    m = {k: float(np.mean([x[k] for x in out])) for k in ("C", "G", "R", "C_se_genes")}
    return dict(**m, C_first=plain[0]["C"], C_second=plain[1]["C"], C_full_map=D.components(t)["C"], rows=len(t))


def amounts(m, n=2000):
    """Amount of every cell type (mean of its own genes, no main axes removed) against the body's clock: p with states exchanged."""
    P, rows, rng = Z["P"], [], np.random.default_rng(6247)
    obs, null, key = [], [], []
    M = []
    for i, t in enumerate(P.t):
        Y = t.Y.copy()
        Y.columns = [D.canonical(c) for c in Y.columns]
        Y = Y.loc[:, ~Y.columns.duplicated() & ~Y.columns.isin(C.EXCLUDED)]
        cells, S = P.amount(Y, t.design, P.atlas.own[P.names[i]])
        B = L.basis(np.c_[np.ones(len(Y)), t.design])
        M.append((cells, S, B))
        key += [(P.names[i], P.organ[i], k) for k in cells]

    def chi(H):
        out = []
        for (cells, S, B), h in zip(M, H):
            h = h - B @ (B.T @ h)
            c, hh = h.T @ S, h.T @ h
            fit = np.einsum("ag,ab,bg->g", c, np.linalg.inv(hh), c)
            out += list(fit / (S**2).sum(0))                                           # share of the variance between donors that goes with the clock
        return np.array(out)

    now = [L.two(t.states[0][0]) for t in P.t] if Z["dry"] is None else Z["dry"]
    obs = chi(now)
    null = np.stack([chi([e[1] for e in W.exchange(P.t, rng)]) for _ in range(n)])
    r = pd.DataFrame(key, columns=["tissue", "organ", "cell"]).assign(variance_with_clock=obs, by_chance=null.mean(0), p=(1 + (null >= obs).sum(0)) / (n + 1))
    r["q"] = multipletests(r.p, method="fdr_bh")[1]
    rows = r
    return rows


def named(P, A):
    """Every daily gene (catalogue of A612, sudden deaths, q < 0.05, no clock or responsive gene) with its makers; and all genes measured, for comparison."""
    cat = pd.read_parquet(DATA / "a612_cache/catalogue.parquet")
    cat = cat[(cat.group == "sudden") & cat.tissue.isin(P.names)]
    out = []
    for t, q in cat.groupby("tissue"):
        o = D.MAP_ORGAN[t]
        m, s = A.maps[o], A.share[t]
        q = q.assign(gene=[D.canonical(g) for g in q.gene]).drop_duplicates("gene").set_index("gene")
        q = q[~q.index.isin(C.EXCLUDED) & ~q.index.str.match(K.SKIP)]
        g = q.index.intersection(s.index)
        v = np.sort(s.loc[g].to_numpy(), 1)
        lv = np.sort(m.level.loc[g].to_numpy(), 1)
        top = s.loc[g].idxmax(1)
        votes, holds = pd.Series(0, index=g), pd.Series(0, index=g)
        for x in m.atlases:                                                            # each atlas on its own, with the merged weights
            L_ = m.tables[x].reindex(g)
            k = [c for c in L_ if c in m.weight[t]]
            p = L_[k].fillna(0) * m.weight[t][k]
            there = top.isin(k) & (p.sum(1) > 0)
            holds += there.astype(int)
            votes += (there & (p.idxmax(1) == top)).astype(int)
        d = pd.DataFrame(dict(tissue=t, organ=o, maker=top, share=v[:, -1], second=[s.columns[j] for j in np.argsort(s.loc[g].to_numpy(), 1)[:, -2]], second_share=v[:, -2], times=(lv[:, -1] + 1) / (lv[:, -2] + 1), own=A.own[t].reindex(g).notna(),
                              atlases=holds, agree=votes, above_map=m.residual[t].reindex(g), donors=q.donors[g], hour=q.hour[g], size=q["size"][g], p=q.p[g], q=q.q[g]))
        out.append(d.reset_index(names="gene"))
        lost = q.index.difference(s.index)
        out.append(pd.DataFrame(dict(gene=lost, tissue=t, organ=o, maker=None, donors=q.donors[lost].to_numpy(), hour=q.hour[lost].to_numpy(), size=q["size"][lost].to_numpy(), p=q.p[lost].to_numpy(), q=q.q[lost].to_numpy())))
    return pd.concat(out, ignore_index=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--n", type=int, default=4000)
    ap.add_argument("--labels", type=int, default=200)
    ap.add_argument("--stat", default="few")
    ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    out = OUT / "dry" if a.dry else OUT
    out.mkdir(parents=True, exist_ok=True)
    Z.update(Q.setup(), stat=a.stat, dry=None)
    P, A = Z["P"], Z["A"]
    if a.dry:
        ex = W.exchange(P.t, np.random.default_rng(624))
        Z["dry"], Z["dry_hour"] = [e[1] for e in ex], [L.two(e[2]) for e in ex]
        P.set(Z["dry"])
    log("ready:", len(P.names), "tissues,", len(Z["U"]), "units")
    ctx = mp.get_context("fork")
    # H624.1
    rows = []
    for study, Lay in (("GSE205155", Z["Lay"]), ("Wu 2020", D.Layers("wu"))):
        r = Q.mix(P, A, Lay, 999 if not a.dry else 49, np.random.default_rng(6244))
        rows.append(dict(study=study, genes=len(Lay.genes), **r, lo_one_sided=r["difference"] - 1.645 * r["se"]))
        log("layers", rows[-1])
    pd.DataFrame(rows).to_csv(out / "mixture.csv", index=False)
    # H624.2: amount of every cell type out of genes and states (chosen on planted programmes); as registered (10 main axes only) beside it
    P2, tests, U = D.Panel(P.t, A, amounts=True), [], []
    for name, panel, kind in (("body, amounts out", P2, "body"), ("hour, amounts out", P2, "hour"), ("body, amounts in", P, "body")):
        Z.update(P=panel, U=D.units(panel))
        with ctx.Pool(a.jobs) as pool:
            t, u = supporting(pool, kind, a.n if not a.dry else 200)
        states(panel, "body")
        if kind == "body":                                                             # errors of size and common share: donors left out in groups
            with ctx.Pool(a.jobs) as pool:
                j = pool.map(_size, range(panel.n_groups))
            for k in ("all", "common"):
                v = np.stack([x[k].to_numpy() for x in j])
                u[k + "_se"] = np.sqrt((len(v) - 1) / len(v) * ((v - v.mean(0)) ** 2).sum(0))
            u["common_share"], u["hour_of_mean"] = u["common"] / u["all"], hours(np.arctan2(u.im, u.re))
        tests.append(t.assign(reading=name)), U.append(u.assign(reading=name))
        log(name, "\n", t.round(4).to_string(index=False), "\n units, q < 0.05:", int((u.q < .05).sum()), "of", len(u))
    pd.concat(U).to_csv(out / "units.csv", index=False)
    pd.concat(tests).to_csv(out / "support.csv", index=False)
    Z.update(P=P, U=D.units(P))
    # H624.3
    R = []
    with ctx.Pool(a.jobs) as pool:
        R.append(parts(pool, "body"))
        log("parts\n", R[-1].round(3).to_string(index=False))
        k, v = kept_by(Z["Kp"].table()), pd.concat([x.kept for x in pool.map(_kept, range(P.n_groups))], axis=1)
    v = v.reindex(k.index).to_numpy()
    k["se"] = np.sqrt((v.shape[1] - 1) / v.shape[1] * ((v - v.mean(1, keepdims=True)) ** 2).sum(1))
    k.to_csv(out / "kept.csv")
    log("share of a gene's rhythm kept between organs\n", k[k.rows >= 200].round(3).to_string())
    Z["table"] = Z["Kp"].table()
    Z["where"] = Z["table"].groupby(["a", "b"]).indices
    with ctx.Pool(a.jobs) as pool:
        null = np.array(pool.map(_labels, range(a.labels if not a.dry else 12)))
    c0 = D.components(Z["table"])["C"]
    log("makers exchanged between genes: C", round(c0, 3), "null", null.mean().round(3), "95 %", np.quantile(null, .95).round(3), "p", (1 + (null >= c0).sum()) / (len(null) + 1))
    pd.DataFrame(dict(C=null)).to_csv(out / "labels.csv", index=False)
    e = without_map_error(P, Z["table"])
    pd.DataFrame([e]).to_csv(out / "map_error.csv", index=False)
    log("error of the map taken out:", {k: round(float(v), 3) for k, v in e.items()})
    Z.pop("table"), Z.pop("where")
    states(P, "hour")
    with ctx.Pool(a.jobs) as pool:
        R.append(parts(pool, "hour"))
    log("by the hour\n", R[-1].round(3).to_string(index=False))
    states(P2, "body")
    Z.update(P=P2, Kp=D.Kept(P2))
    with ctx.Pool(a.jobs) as pool:
        R.append(parts(pool, "body, amounts of cell types out"))
    log("amounts out\n", R[-1].round(3).to_string(index=False))
    pd.concat(R).to_csv(out / "parts.csv", index=False)
    Z.update(P=P, Kp=D.Kept(P))
    states(P, "body")
    am = amounts(None, 2000 if not a.dry else 200)
    am.to_csv(out / "amounts.csv", index=False)
    log("amounts of cell types that go with the body's clock, q < 0.05:", int((am.q < .05).sum()), "of", len(am))
    if not a.dry:
        named(P, A).to_parquet(DATA / "a624_cache/genes_by_maker.parquet")
    log("done")
