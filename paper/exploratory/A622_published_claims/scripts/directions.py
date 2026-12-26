"""A622, H622.5: do the published directions of the clock genes return in other patients?

    python directions.py terms --jobs 6    # ../output/directions.pkl: change of every named gene in the linked cohorts of A619, and with the groups exchanged
    python directions.py power             # ../output/directions_power.json: pairs, and the share that chance reaches; the observed share is not computed
    python directions.py score             # ../output/directions.csv (pairs), directions_test.csv (by gene, disease and all)

A paper votes +1 (higher in disease) or -1 (lower) for a gene in the cohorts of its disease and tissue that it did not use itself; the majority decides, ties are left out."""
from __future__ import annotations

import argparse
import json
import pickle
import warnings
from collections import defaultdict
from multiprocessing import Pool

import levels as V
import numpy as np
import pandas as pd
from clocksync.genes import canonical

M, Q, K, OUT, SEED = V.M, V.Q, V.K, V.OUT, V.SEED
LIST = OUT.parent
_T: list = []


def votes() -> pd.DataFrame:
    c = pd.read_csv(LIST / "claims.csv", dtype=str).fillna("")
    v, n = defaultdict(int), defaultdict(int)
    for r in c[c.other_patients != ""].itertuples():
        g = {s: {canonical(x.strip()) for x in t.split(";") if x.strip()} for s, t in ((-1, r.genes_down), (1, r.genes_up))}
        for s in g:
            for gene in g[s] - g[-s]:
                for cohort in r.other_patients.split("; "):
                    v[r.disease_tissue, cohort, gene] += s
                    n[r.disease_tissue, cohort, gene] += 1
    T = pd.DataFrame([dict(disease_tissue=a, cohort=b, gene=g, sign=int(np.sign(s)), papers=n[a, b, g]) for (a, b, g), s in v.items()])
    return T[T.sign != 0].reset_index(drop=True)


def cohort(i):
    c, genes = _T[i]
    Q.limit_threads(1)
    warnings.filterwarnings("ignore")
    m, case, strata = K.select(pd.read_csv(M.ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)
    st = np.zeros(len(case), int) if strata is None else pd.factorize(strata)[0]
    unit = pd.factorize(m.person)[0] if c["design"] == "pairs" else None
    X, D = V.A.expression(c["bundle"], m["sample"]), V.A.covariates(m)
    D = D.fillna(D.mean())
    D = D.loc[:, D.std() > 0].to_numpy(float)
    D = (D - D.mean(0)) / D.std(0) if D.shape[1] and unit is None else None
    Y = X.y.to_numpy(float)
    Y = Y - Y.mean(1, keepdims=True)
    genes = [g for g in genes if g in X.y.columns]
    y = Y[:, X.y.columns.get_indexer(genes)]
    d, v, raw = V.differences(y, case, st, unit, D)
    P = M.resample(case, st, unit, np.random.default_rng([SEED, 40, i]), V.N_PERM)[1]
    return dict(name=c["name"], genes=genes, d=d, v=v, raw=raw, null=np.array([V.differences(y, p, st, unit, D)[0] for p in P]), n_case=int(case.sum()), n_control=int((~case).sum()))


def stage_terms(a):
    T = votes()
    g = T.groupby("cohort").gene.agg(lambda s: sorted(set(s)))
    main = {r["name"] for r in Q.main_pool(pickle.load(open(Q.OUT / "terms.pkl", "rb")))}
    _T[:] = [(c, g[c["name"]]) for c in M.contrasts() if c["name"] in g.index and c["name"] in main]
    with Pool(a.jobs) as p:
        R = p.map(cohort, range(len(_T)), chunksize=1)
    pickle.dump(R, open(OUT / "directions.pkl", "wb"))
    print(len(R), "cohorts,", sum(len(r["genes"]) for r in R), "genes x cohorts measured; pairs with a published sign:", len(T))


def load():
    R = {r["name"]: r for r in pickle.load(open(OUT / "directions.pkl", "rb"))}
    T = votes()
    T = T[[c in R and g in R[c]["genes"] for c, g in zip(T.cohort, T.gene)]].reset_index(drop=True)
    at = [(R[c], R[c]["genes"].index(g)) for c, g in zip(T.cohort, T.gene)]
    null = np.array([np.sign(r["null"][:, j]) * s for (r, j), s in zip(at, T.sign)]) > 0          # pairs x exchanges: published sign met
    return T, at, null


def main(stage):
    T, at, null = load()
    share = null.mean(0)
    if stage == "power":
        out = dict(pairs=len(T), cohorts=T.cohort.nunique(), classes=T.disease_tissue.nunique(), genes=T.gene.nunique(), lower=int((T.sign < 0).sum()), higher=int((T.sign > 0).sum()), share_by_chance=float(share.mean()), spread=float(share.std()), share_needed=float(np.quantile(share, .95)))
        json.dump(out, open(OUT / "directions_power.json", "w"), indent=1)
        return print(json.dumps(out, indent=1))
    T["change_sd"], T["z"], T["fold"] = [r["d"][j] for r, j in at], [r["d"][j] / np.sqrt(r["v"][j]) for r, j in at], [np.exp(r["raw"][j]) for r, j in at]
    T["met"] = np.sign(T.change_sd) == T.sign
    T.to_csv(OUT / "directions.csv", index=False)
    rows = []
    for name, k in [("all pairs", np.ones(len(T), bool)), *((f"gene: {g}", (T.gene == g).to_numpy()) for g in T.gene.value_counts().index), *((f"disease: {d}", (T.disease_tissue == d).to_numpy()) for d in T.disease_tissue.unique())]:
        s = null[k].mean(0)
        sure = k & (np.abs(T.z) > 1.96).to_numpy()
        rows.append(dict(what=name, pairs=int(k.sum()), cohorts=T.cohort[k].nunique(), published_lower=int((T.sign[k] < 0).sum()), met=T.met[k].mean(), chance_95=np.quantile(s, .95), p=(1 + np.sum(s >= T.met[k].mean() - 1e-9)) / (1 + len(s)), changed_at_all=sure.sum() / k.sum(), met_if_changed=T.met[sure].mean() if sure.any() else np.nan))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "directions_test.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("terms", "power", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    stage_terms(a) if a.stage == "terms" else main(a.stage)
