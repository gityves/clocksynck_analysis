"""A488 post hoc E1 (registered in paper/docs/registered_experiments.md, "A488 post hoc E1"): partial own|host and
host|own correlations of the output programme, cross-half, with the A488 companions.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A488_cancer_outputs/scripts/a488_posthoc.py --jobs 4
-> output/posthoc/{tests,per_cancer}.csv
"""
from __future__ import annotations

import argparse
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

import a488 as R
from clocksync.config import limit_threads
from clocksync.paired import pseudo_waveforms

S, BASE = R.S, R.BASE


def resid(z, x):
    """z minus its complex least-squares projection on x (both centred)."""
    z, x = z - z.mean(), x - x.mean()
    return z - (np.sum(z * np.conj(x)) / np.sum(abs(x) ** 2)) * x


def partials(h, wfO, f, wfK=BASE):
    kA, kB = R.zstate(h, wfK, "A"), R.zstate(h, wfK, "B")
    oA, oB = R.zstate(h, wfO, "A"), R.zstate(h, wfO, "B")
    own = (R.ccorr(resid(oB, f), resid(kA, f)) + R.ccorr(resid(oA, f), resid(kB, f))) / 2
    host = (R.ccorr(resid(oB, kA), resid(f, kA)) + R.ccorr(resid(oA, kB), resid(f, kB))) / 2
    raw = (R.ccorr(oB, kA) + R.ccorr(oA, kB)) / 2
    return dict(own_given_host=own, host_given_own=host, own=raw)


# ---- E2 ------------------------------------------------------------------------------------------------------------------

N_PERM_PH = 200


def lock_classes(P):
    t = pd.read_csv(R.A100)
    m = t[t.gene.isin(P.gene)].groupby("gene").lock.median()
    return {"locked": P[P.gene.isin(m.index[m >= 0.8])], "cue_like": P[P.gene.isin(m.index[m < 0.5])]}


def task_e2(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    W = R._W
    h, f, P = W["halves"][unit][c], W["host"][unit][c], W["P"]
    genes = [g for g in h.genes if g in h.log_mean.index]
    wfO = R.wf_of(P, genes)
    k = W["k"][c]
    out = dict(core=partials(h, wfO, f, R.S.CORE))
    perm = []
    for j in range(N_PERM_PH):
        Pj = P.assign(acro_h=P.acro_h.to_numpy()[np.random.default_rng([R.SEED, 5, j]).permutation(len(P))])
        perm.append(partials(h, R.wf_of(Pj, genes), f))
    out["perm"] = perm
    out["responsive"] = [partials(h, w, f) for w in pseudo_waveforms(
        h.log_mean, R.N_SET, np.random.default_rng([R.SEED, 7, S.UNITS.index(unit), k]), wfO, "responsive")]
    for cl, Pc in W["classes"].items():
        wc = R.wf_of(Pc, genes)
        out[cl] = partials(h, wc, f)
        out[f"{cl}_comp"] = [partials(h, w, f) for w in pseudo_waveforms(
            h.log_mean, R.N_SET, np.random.default_rng([R.SEED, 8, S.UNITS.index(unit), k, cl == "locked"]), wc, "matched")]
    return unit, c, out


def task(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    W = R._W
    h, f, P = W["halves"][unit][c], W["host"][unit][c], W["P"]
    wfO = R.wf_of(P, [g for g in h.genes if g in h.log_mean.index])
    obs = partials(h, wfO, f)
    ws = pseudo_waveforms(h.log_mean, R.N_SET, np.random.default_rng([R.SEED, S.UNITS.index(unit), W["k"][c]]), wfO, "matched")
    return unit, c, obs, [partials(h, w, f) for w in ws]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--e2", action="store_true")
    ap.add_argument("--e3", action="store_true")
    ap.add_argument("--e4", action="store_true")
    ap.add_argument("--e5", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    out = R.OUT / "posthoc"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    P = R.programme()
    A = pd.read_parquet(R.PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache/anchors.parquet")
    halves, host = {}, {}
    for unit, key in (("cancer", "full"), ("fibroblast", "loo")):  # the A488 units, rebuilt by the same rule
        halves[unit], host[unit] = {}, {}
        for c, G in S.load(unit).items():
            hs = R.Q.host_states(A, c)
            if key not in hs:
                continue
            fr = hs[key]
            fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
            keep = [d for d in S.Halves(G).a.index if d in fmap]
            if len(keep) < S.MIN_PATIENTS:
                continue
            h = S.Halves(G[G.donor.isin(keep)])
            R._W.setdefault("Gc", {})[c] = G[G.donor.isin(keep)] if unit == "cancer" else R._W.get("Gc", {}).get(c)
            f = np.array([fmap[d] for d in h.a.index])
            halves[unit][c], host[unit][c] = h, h.R @ f.real + 1j * (h.R @ f.imag)
    allc = sorted({c for u in halves.values() for c in u})
    R._W.update(halves=halves, host=host, P=P, n_set=R.N_SET, k={c: i for i, c in enumerate(allc)}, classes=lock_classes(P))
    if args.e2:
        return e2(halves, args, t0)
    if args.e3:
        return e3(halves, args, t0)
    if args.e4:
        return e4(halves, args, t0)
    if args.e5:
        return e5(halves, args, t0)
    with Pool(args.jobs) as pool:
        res = pool.map(task, [(u, c) for u in halves for c in halves[u]], chunksize=1)
    per, rows = [], []
    by = {(u, c): (o, cm) for u, c, o, cm in res}
    for u, c, o, cm in res:
        per.append(dict(unit=u, cancer=c, patients=halves[u][c].n, **{f"{k}_abs": abs(v) for k, v in o.items()},
                        **{f"{k}_arg_h": np.angle(v) * 12 / np.pi for k, v in o.items()},
                        **{f"{k}_pct": float(np.mean([abs(x[k]) < abs(v) for x in cm])) for k, v in o.items()}))
    for u in halves:
        cs_ = list(halves[u])
        w = np.array([halves[u][c].n for c in cs_], float)
        r = dict(unit=u, cancers=len(cs_), patients=int(w.sum()))
        for k, agg in (("own_given_host", lambda v: v), ("host_given_own", abs)):
            z = sum(wi * agg(by[(u, c)][0][k]) for wi, c in zip(w, cs_)) / w.sum()
            zc = np.array([abs(sum(wi * agg(by[(u, c)][1][j][k]) for wi, c in zip(w, cs_)) / w.sum()) for j in range(R.N_SET)])
            r.update({f"{k}_abs": abs(z), f"{k}_arg_h": float(np.angle(z) * 12 / np.pi), f"{k}_comp_median": float(np.median(zc)),
                      f"{k}_comp_q95": float(np.quantile(zc, 0.95)), f"{k}_pct": float(np.mean(zc < abs(z))),
                      f"{k}_pass": bool(abs(z) > np.quantile(zc, 0.95))})
        rows.append(r)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.set_option("display.width", 250)
    print(T.round(3).T.to_string())
    print(pd.DataFrame(per).round(3).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min")


N_PERM_CL = 1000


def class_perms(classes):
    """j -> (locked genes, cue-like genes) under permuted labels of the 66 genes (sizes kept)."""
    L, C = list(classes["locked"].gene), list(classes["cue_like"].gene)
    g = np.array(L + C)
    out = []
    for j in range(N_PERM_CL):
        p = np.random.default_rng([R.SEED, 9, j]).permutation(len(g))
        out.append((set(g[p[:len(L)]]), set(g[p[len(L):]])))
    return out


def task_e3(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    W = R._W
    h, f, P = W["halves"][unit][c], W["host"][unit][c], W["P"]
    genes = [g for g in h.genes if g in h.log_mean.index]
    obs = {cl: partials(h, R.wf_of(Pc, genes), f) for cl, Pc in W["classes"].items()}
    perm = []
    for L, C in W["cperm"]:
        perm.append((partials(h, R.wf_of(P[P.gene.isin(L)], genes), f), partials(h, R.wf_of(P[P.gene.isin(C)], genes), f)))
    return unit, c, obs, perm


def e3(halves, args, t0):
    out = R.OUT / "posthoc_e3"
    out.mkdir(parents=True, exist_ok=True)
    R._W["cperm"] = class_perms(R._W["classes"])
    with Pool(args.jobs) as pool:
        res = pool.map(task_e3, [(u, c) for u in halves for c in halves[u]], chunksize=1)
    by = {(u, c): (o, p) for u, c, o, p in res}
    rows = []
    for u in halves:
        cs_ = list(halves[u])
        w = np.array([halves[u][c].n for c in cs_], float)
        for k, sign in (("own_given_host", 1), ("host_given_own", -1)):
            D = sign * (pool_val([by[(u, c)][0]["locked"] for c in cs_], w, k) - pool_val([by[(u, c)][0]["cue_like"] for c in cs_], w, k))
            Dp = np.array([sign * (pool_val([by[(u, c)][1][j][0] for c in cs_], w, k) - pool_val([by[(u, c)][1][j][1] for c in cs_], w, k))
                           for j in range(N_PERM_CL)])
            rows.append(dict(unit=u, readout=k, D="locked - cue_like" if sign == 1 else "cue_like - locked", observed=D,
                             null_median=float(np.median(Dp)), null_q95=float(np.quantile(Dp, .95)),
                             p=float((1 + np.sum(Dp >= D)) / (1 + len(Dp)))))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    print(T.round(4).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min")


def e4_sets(P):
    t = pd.read_csv(R.A100)
    m = t[t.gene.isin(P.gene)].groupby("gene").lock.median()
    Q = P.set_index("gene").join(m.rename("lock"))
    L = Q[Q.lock >= 0.8].amp.copy()
    C = Q[Q.lock < 0.5].amp.sort_values(ascending=False)
    pick = []
    for a in C:
        g = (L.drop(pick) - a).abs().idxmin()
        pick.append(g)
    return {"locked_ampmatched": P[P.gene.isin(pick)], "intermediate": P[P.gene.isin(Q.index[(Q.lock >= 0.5) & (Q.lock < 0.8)])]}


def task_e4(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    W = R._W
    h, f = W["halves"][unit][c], W["host"][unit][c]
    genes = [g for g in h.genes if g in h.log_mean.index]
    out = {}
    for i, (cl, Pc) in enumerate(W["e4"].items()):
        wc = R.wf_of(Pc, genes)
        out[cl] = partials(h, wc, f)
        out[f"{cl}_comp"] = [partials(h, w, f) for w in pseudo_waveforms(
            h.log_mean, R.N_SET, np.random.default_rng([R.SEED, 10, S.UNITS.index(unit), W["k"][c], i]), wc, "matched")]
    return unit, c, out


def e4(halves, args, t0):
    out = R.OUT / "posthoc_e4"
    out.mkdir(parents=True, exist_ok=True)
    R._W["e4"] = e4_sets(R._W["P"])
    with Pool(args.jobs) as pool:
        res = pool.map(task_e4, [(u, c) for u in halves for c in halves[u]], chunksize=1)
    by = {(u, c): o for u, c, o in res}
    rows = []
    for u in halves:
        cs_ = list(halves[u])
        w = np.array([halves[u][c].n for c in cs_], float)
        for cl, Pc in R._W["e4"].items():
            for k in ("own_given_host", "host_given_own"):
                o = pool_val([by[(u, c)][cl] for c in cs_], w, k)
                cm = np.array([pool_val([by[(u, c)][f"{cl}_comp"][j] for c in cs_], w, k) for j in range(R.N_SET)])
                rows.append(dict(unit=u, set=cl, genes=len(Pc), median_amp=float(Pc.amp.median()), readout=k, observed=o,
                                 comp_median=float(np.median(cm)), comp_q95=float(np.quantile(cm, .95)), comp_pct=float(np.mean(cm < o))))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    print(T.round(4).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min")


def mresid(z, X):
    """z minus its complex least-squares fit on the columns of X (with intercept)."""
    X = np.column_stack([np.ones(len(z)), X])
    b = np.linalg.lstsq(X, z, rcond=None)[0]
    return z - X @ b


def own_given(h, wfO, X, wfK=BASE):
    kA, kB = R.zstate(h, wfK, "A"), R.zstate(h, wfK, "B")
    oA, oB = R.zstate(h, wfO, "A"), R.zstate(h, wfO, "B")
    return dict(own_given_host=(R.ccorr(mresid(oB, X), mresid(kA, X)) + R.ccorr(mresid(oA, X), mresid(kB, X))) / 2)


def task_e5(t):
    c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    W = R._W
    h, hf, f, P = W["e5"][c]["h"], W["e5"][c]["hf"], W["e5"][c]["f"], W["P"]
    genes = [g for g in h.genes if g in h.log_mean.index and g in hf.genes]
    wfO = R.wf_of(P, genes)
    def X_of(w):
        return np.column_stack([f, R.zstate(hf, BASE, "S"), R.zstate(hf, w, "S")])
    obs = dict(full=own_given(h, wfO, X_of(wfO))["own_given_host"], host_only=own_given(h, wfO, f[:, None])["own_given_host"])
    k = W["k"][c]
    comp = [own_given(h, w, X_of(w))["own_given_host"] for w in pseudo_waveforms(
        h.log_mean.reindex(genes).dropna(), R.N_SET, np.random.default_rng([R.SEED, 11, k]), wfO, "matched")]
    perm = []
    for j in range(N_PERM_PH):
        Pj = P.assign(acro_h=P.acro_h.to_numpy()[np.random.default_rng([R.SEED, 5, j]).permutation(len(P))])
        wj = R.wf_of(Pj, genes)
        perm.append(own_given(h, wj, X_of(wj))["own_given_host"])
    return c, h.n, obs, comp, perm


def e5(halves, args, t0):
    out = R.OUT / "posthoc_e5"
    out.mkdir(parents=True, exist_ok=True)
    fib = S.load("fibroblast")
    sets = {}
    for c, h in halves["cancer"].items():
        if c not in fib:
            continue
        hf_all = S.Halves(fib[c])
        common = [d for d in h.a.index if d in set(hf_all.a.index)]
        if len(common) < S.MIN_PATIENTS:
            continue
        G = R._W["Gc"][c]
        hc = S.Halves(G[G.donor.isin(common)])
        hf = S.Halves(fib[c][fib[c].donor.isin(common)])
        fmap = dict(zip(h.a.index, R._W["host"]["cancer"][c]))
        f = np.array([fmap[d] for d in hc.a.index])
        assert list(hc.a.index) == list(hf.a.index)
        sets[c] = dict(h=hc, hf=hf, f=f)
    R._W["e5"] = sets
    with Pool(args.jobs) as pool:
        res = pool.map(task_e5, list(sets), chunksize=1)
    w = np.array([n for _, n, *_ in res], float)
    rows = [dict(cancer=c, patients=n, full_abs=abs(o["full"]), host_only_abs=abs(o["host_only"]),
                 full_arg_h=np.angle(o["full"]) * 12 / np.pi) for c, n, o, cm, pm in res]
    agg = lambda vals: abs(sum(wi * v for wi, v in zip(w, vals)) / w.sum())  # noqa: E731
    o_full, o_host = agg([r[2]["full"] for r in res]), agg([r[2]["host_only"] for r in res])
    cm = np.array([agg([r[3][j] for r in res]) for j in range(R.N_SET)])
    pm = np.array([agg([r[4][j] for r in res]) for j in range(N_PERM_PH)])
    T = pd.DataFrame([dict(cancers=len(res), patients=int(w.sum()), own_given_host_and_fibroblast=o_full,
                           own_given_host_same_patients=o_host, comp_q95=float(np.quantile(cm, .95)), comp_pct=float(np.mean(cm < o_full)),
                           perm_q95=float(np.quantile(pm, .95)), perm_pct=float(np.mean(pm < o_full)),
                           arg_h=float(np.angle(sum(wi * r[2]["full"] for wi, r in zip(w, res))) * 12 / np.pi))])
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(rows).to_csv(out / "per_cancer.csv", index=False)
    print(T.round(3).T.to_string())
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min")


def pool_val(vals, w, k):
    agg = abs if k == "host_given_own" else (lambda v: v)
    return abs(sum(wi * agg(v[k]) for wi, v in zip(w, vals)) / w.sum())


def e2(halves, args, t0):
    out = R.OUT / "posthoc_e2"
    out.mkdir(parents=True, exist_ok=True)
    with Pool(args.jobs) as pool:
        res = pool.map(task_e2, [(u, c) for u in halves for c in halves[u]], chunksize=1)
    E1 = pd.read_csv(R.OUT / "posthoc/per_cancer.csv")
    by = {(u, c): o for u, c, o in res}
    rows = []
    for u in halves:
        cs_ = list(halves[u])
        w = np.array([halves[u][c].n for c in cs_], float)
        base = {c: None for c in cs_}
        # observed 14-gene values (recomputed: same function as E1)
        obs = {c: partials(halves[u][c], R.wf_of(R._W["P"], [g for g in halves[u][c].genes if g in halves[u][c].log_mean.index]),
                           R._W["host"][u][c]) for c in cs_}
        for k in ("own", "own_given_host"):
            o = pool_val([obs[c] for c in cs_], w, k)
            pe = np.array([pool_val([by[(u, c)]["perm"][j] for c in cs_], w, k) for j in range(N_PERM_PH)])
            rs = np.array([pool_val([by[(u, c)]["responsive"][j] for c in cs_], w, k) for j in range(R.N_SET)])
            co = pool_val([by[(u, c)]["core"] for c in cs_], w, k)
            loo = [pool_val([obs[c] for c in cs_ if c != d], w[[c != d for c in cs_]], k) for d in cs_]
            rows.append(dict(unit=u, check="a_b_c_d", readout=k, observed=o, perm_phase_median=float(np.median(pe)),
                             perm_phase_q95=float(np.quantile(pe, .95)), perm_phase_pct=float(np.mean(pe < o)),
                             responsive_median=float(np.median(rs)), responsive_q95=float(np.quantile(rs, .95)),
                             responsive_pct=float(np.mean(rs < o)), core=co, loo_min=float(min(loo)), loo_max=float(max(loo))))
        for cl in R._W["classes"]:
            for k in ("own_given_host", "host_given_own"):
                o = pool_val([by[(u, c)][cl] for c in cs_], w, k)
                cm = np.array([pool_val([by[(u, c)][f"{cl}_comp"][j] for c in cs_], w, k) for j in range(R.N_SET)])
                rows.append(dict(unit=u, check=f"e_{cl}", readout=k, observed=o, comp_median=float(np.median(cm)),
                                 comp_q95=float(np.quantile(cm, .95)), comp_pct=float(np.mean(cm < o)),
                                 genes=len(R._W["classes"][cl])))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(T.round(3).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
