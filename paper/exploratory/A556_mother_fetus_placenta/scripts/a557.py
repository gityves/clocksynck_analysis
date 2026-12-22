"""A557 (registered 2026-12-22): do the cell types of the fetus share one clock state, and do those of the mother? (GSE342598)

    python a557.py --stage power | score
Outputs: `../output/a557_<stage>/`: power.csv | tests.csv, pairs.csv, companions.csv.
"""
import argparse
from itertools import combinations

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import a556 as A
import clocksync as cs
from clocksync.config import limit_threads
from clocksync.paired import projector, pseudo_waveforms, states
from clocksync.stats import holm

SIDES = dict(fetus=("cyto_F", "evt_F", "macro_F"), mother=("decidual_M", "myeloid_M", "lymph_M"))
LYMPH = (0, 2, 12, 15, 16)
SEED = 557


def table():
    """The A556 pseudobulks with the mother's lymphocytes added."""
    f = A.DATA / "pseudobulk_a557.pkl"
    if not f.exists():
        base = pd.read_pickle(A.DATA / "pseudobulk.pkl")
        d, parts = A.labels(), []
        for h5 in sorted((A.DATA / "h5").glob("*.h5")):
            library = h5.name.split("_", 1)[1].split(".")[0]
            with h5py.File(h5) as h:
                m = h["matrix"]
                x = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
                genes, cells = m["features/name"][:].astype(str), pd.Index(m["barcodes"][:].astype(str))
            c = d[(d.Library == library) & d.cluster.isin(LYMPH) & (d.Origin2 == "M")]
            for pregnancy, g in c.groupby("pregnancy"):
                if len(g) >= A.MIN_CELLS:
                    at = cells.get_indexer(g.NEW_BARCODE.str[len(library) + 1:])
                    assert (at >= 0).all()
                    y = pd.Series(np.asarray(x[:, at].sum(1)).ravel(), index=genes).groupby(level=0).sum()
                    parts.append({"pregnancy": pregnancy, "compartment": "lymph_M", "library": library, "status": g.Preeclampsia.iloc[0],
                                  "cells": len(g), "depth": float(y.sum()), **y.to_dict()})
        pd.concat([base, pd.DataFrame(parts)[base.columns]], ignore_index=True).to_pickle(f)
    return pd.read_pickle(f)


class Side:
    def __init__(self, t, names):
        X = {c: t[t.compartment == c].set_index("pregnancy") for c in names}
        ids = sorted(set.intersection(*(set(x.index) for x in X.values())))
        lib = X[names[0]].library[ids]
        ids = lib.index[lib.map(lib.value_counts()) >= 2]
        self.names, self.ids, self.X = names, ids, {c: x.loc[ids] for c, x in X.items()}
        self.library = pd.factorize(lib[ids])[0]
        self.design = np.column_stack([np.eye(self.library.max() + 1)[self.library], (self.X[names[0]].status == "Case").to_numpy(float)])
        self.H = np.eye(len(ids)) - self.design @ np.linalg.pinv(self.design)

    def z(self, w):
        out = []
        for c in self.names:
            x = self.X[c]
            s = self.H @ states(x, projector(x, w), w, x.depth.to_numpy(float))[0]
            out.append(s[:, 0] + 1j * s[:, 1])
        return out

    def shuffled(self, z, n, rng):
        rows = [np.flatnonzero(self.library == l) for l in np.unique(self.library)]
        out = []
        for a in z:
            order = np.tile(np.arange(len(a)), (n, 1))
            for r in rows:
                order[:, r] = rng.permuted(np.tile(r, (n, 1)), axis=1)
            out.append(a[order])
        return out


def pairs(z):
    return np.array([A.coherence(a, b) for a, b in combinations(z, 2)])


def power(n_sim=1000, n_perm=999):
    t, rows = table()[["pregnancy", "compartment", "library", "status", "depth"]], []
    for side, names in SIDES.items():
        s, rng = Side(t, names), np.random.default_rng([SEED, 0])
        n = len(s.ids)
        normal = lambda: (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)
        for rho in (0, 0.2, 0.3, 0.4, 0.5, 0.6):
            hits = 0
            for _ in range(n_sim):
                f = normal()
                z = [s.H @ (np.sqrt(rho) * f + np.sqrt(1 - rho) * normal()) for _ in names]
                hits += (1 + (pairs(s.shuffled(z, n_perm, rng)).mean(0) >= pairs(z).mean()).sum()) / (1 + n_perm) < 0.025
            rows.append(dict(side=side, n=n, libraries=s.library.max() + 1, correlation=rho, power=hits / n_sim))
    T = pd.DataFrame(rows).pivot(index=["side", "n", "libraries"], columns="correlation", values="power")
    out = A.OUT / "a557_power"
    out.mkdir(parents=True, exist_ok=True)
    T.to_csv(out / "power.csv")
    print("power at p < 0.025 (Holm, first step)\n", T.to_string())


def score():
    t, w = table(), cs.gtex()
    core, out = w.drop(["PER1", "PER2", "NR1D1"]), A.OUT / "a557_score"
    out.mkdir(parents=True, exist_ok=True)
    tests, prs, comp, mean_state = [], [], [], {}
    for k, (side, names) in enumerate(SIDES.items()):
        s, r = Side(t, names), dict(side=side)
        for name, wave in (("", w), ("core_", core)):
            z, rng = s.z(wave), np.random.default_rng([SEED, 1, k])
            obs, null = pairs(z), pairs(s.shuffled(z, A.N_PERM, rng))
            r |= {f"{name}R": obs.mean(), f"{name}null_q95": np.quantile(null.mean(0), 0.95), f"{name}p": (1 + (null.mean(0) >= obs.mean()).sum()) / (1 + A.N_PERM)}
            if not name:
                r["n"] = len(s.ids)
                mean_state[side] = pd.Series(sum(a / np.sqrt(np.mean(np.abs(a) ** 2)) for a in z), index=s.ids)
                prs += [dict(side=side, pair=" x ".join(p), r=o, p=(1 + (q >= o).sum()) / (1 + A.N_PERM)) for p, o, q in zip(combinations(names, 2), obs, null)]
        x = t[t.compartment.isin(names)]
        means = x[t.columns[6:]].groupby(x.compartment).mean()
        genes = [g for g in means if g in w.genes or (means[g] >= 1).all()]
        level = pd.Series(np.log((x[genes].to_numpy(float) / x.depth.to_numpy(float)[:, None]).mean(0)), index=genes)
        for tag, kind in enumerate(("matched", "responsive_broad")):
            v = np.array([pairs(s.z(q)).mean() for q in pseudo_waveforms(level, A.N_SETS, np.random.default_rng([SEED, 2, k, tag]), w, kind=kind)])
            comp += [dict(side=side, kind=kind, set=j, R=a) for j, a in enumerate(v)]
            r |= {f"{kind}_median": np.median(v), f"{kind}_q95": np.quantile(v, 0.95), f"{kind}_percentile": np.mean(v < r["R"])}
        tests.append(r)
    T = pd.DataFrame(tests)
    T["p_holm"] = holm(T.p.to_numpy())
    T["pass"] = (T.p_holm < 0.05) & (T.R > T.matched_q95) & (T.R > T.responsive_broad_q95)
    for name, x in dict(tests=T, pairs=pd.DataFrame(prs), companions=pd.DataFrame(comp)).items():
        x.to_csv(out / f"{name}.csv", index=False)
    print(T.round(3).set_index("side").T.to_string(), "\n", pd.DataFrame(prs).round(3).to_string(index=False))
    f, m = mean_state["fetus"], mean_state["mother"]
    ids = f.index.intersection(m.index)
    lib = t.drop_duplicates("pregnancy").set_index("pregnancy").library[ids]
    ids = ids[(lib.map(lib.value_counts()) >= 2).to_numpy()]
    L = pd.factorize(lib[ids])[0]
    c = lambda x: x[ids].to_numpy() - np.array([x[ids].to_numpy()[L == l].mean() for l in L])
    a, b, rng = c(f), c(m), np.random.default_rng([SEED, 3])
    order = np.tile(np.arange(len(a)), (A.N_PERM, 1))
    for l in np.unique(L):
        rows = np.flatnonzero(L == l)
        order[:, rows] = rng.permuted(np.tile(rows, (A.N_PERM, 1)), axis=1)
    o = A.coherence(a, b)
    X = pd.DataFrame([dict(n=len(a), r=o, p=(1 + (A.coherence(a, b[order]) >= o).sum()) / (1 + A.N_PERM))])
    X.to_csv(out / "mean_fetus_mother.csv", index=False)
    print("mean fetal against mean maternal state\n", X.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    limit_threads(4)
    {"power": power, "score": score}[ap.parse_args().stage]()
