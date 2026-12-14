"""A489 (registered in paper/docs/registered_experiments.md, "A489"): replication of A488 in the A441 patients outside the
A486 half-split set (pseudobulk-only sources), same-sample readouts.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A488_cancer_outputs/scripts/a489.py [--check] --jobs 4
-> output/a489[_check]/{tests,per_cancer}.csv
"""
from __future__ import annotations

import argparse
import glob
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

import a488 as R
import a488_posthoc as E
from clocksync.config import limit_threads
from clocksync.paired import projector, pseudo_waveforms
from common import development as dev

S, BASE = R.S, R.BASE
SEED = 489
CACHE = R.PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache"
META = ["donor", "compartment", "stratum", "depth"]


class Unit:
    def __init__(self, G: pd.DataFrame):
        self.G = G.reset_index(drop=True)
        self.n = len(G)
        self.depth = self.G.depth.to_numpy(float)
        st = self.G.stratum.astype(str).to_numpy()
        self.codes = pd.factorize(st)[0]
        Z = pd.get_dummies(pd.Series(st), drop_first=True).to_numpy(float).reshape(self.n, -1)
        M = np.column_stack([np.ones(self.n), Z])
        self.R = np.eye(self.n) - M @ np.linalg.pinv(M)
        self.genes = [g for g in self.G.columns if g not in META]
        self.log_mean = dev.log_mean(self.G[self.genes], self.depth)

    def z(self, wf):
        g = list(wf.genes)
        c = self.G[g].to_numpy(float)
        L = projector(pd.DataFrame(c, columns=g), wf, counts=True)
        b = (self.R @ np.log((c + 0.5) / self.depth[:, None])) @ L.T
        return b[:, 0] + 1j * b[:, 1]


def readouts(u: Unit, wfO, f):
    o, k = u.z(wfO), u.z(BASE)
    return dict(within_given_host=R.ccorr(E.resid(o, f), E.resid(k, f)), within=R.ccorr(o, k), host=R.ccorr(o, f))


_W: dict = {}


def task(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    u, f, P = _W["units"][unit][c], _W["host"][unit][c], _W["P"]
    genes = [g for g in u.genes if g in u.log_mean.index]
    wfO = R.wf_of(P, genes)
    obs = readouts(u, wfO, f)
    comp = [readouts(u, w, f) for w in pseudo_waveforms(
        u.log_mean, _W["n"], np.random.default_rng([SEED, S.UNITS.index(unit), _W["k"][c]]), wfO, "matched")]
    perm = []
    for j in range(_W["n"]):
        Pj = P.assign(acro_h=P.acro_h.to_numpy()[np.random.default_rng([SEED, 5, j]).permutation(len(P))])
        perm.append(readouts(u, R.wf_of(Pj, genes), f))
    return unit, c, len(wfO.genes), obs, comp, perm


def pool_val(vals, w, k):
    agg = abs if k == "host" else (lambda v: v)
    return abs(sum(wi * agg(v[k]) for wi, v in zip(w, vals)) / w.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    t0 = time.time()
    out = R.OUT / ("a489_check" if args.check else "a489")
    out.mkdir(parents=True, exist_ok=True)
    built = set()
    for f in glob.glob(str(S.OUT / "cache/half_*_patients.csv")):
        built |= set(pd.read_csv(f).donor)
    donors = pd.read_csv(CACHE / "donors.csv")
    rest = donors[~donors.donor.isin(built)]
    cancers = [c for c, n in rest.groupby("cancer").donor.nunique().items() if n >= S.MIN_PATIENTS]
    A = pd.read_parquet(CACHE / "anchors.parquet")
    P = R.programme()
    units, host = {}, {}
    rows_design = []
    for unit, key, pre in (("cancer", "full", "mal"), ("fibroblast", "loo", "fib")):
        units[unit], host[unit] = {}, {}
        for c in cancers:
            fpath = CACHE / f"{pre}_{c}.parquet"
            if not fpath.exists():
                continue
            hs = R.Q.host_states(A, c)
            if key not in hs:
                continue
            fr = hs[key]
            fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
            G = pd.read_parquet(fpath)
            G = G[G.donor.isin(set(rest.donor)) & G.donor.isin(fmap)]
            if G.donor.nunique() < S.MIN_PATIENTS:
                continue
            G = G.groupby("donor", as_index=False).first() if G.donor.duplicated().any() else G
            if args.check:  # clock and programme genes permuted across patients within stratum
                g = [x for x in G.columns if x in set(BASE.genes) | set(P.gene)]
                rng = np.random.default_rng([SEED, 77, len(units[unit])])
                v = G[g].to_numpy(float) / G.depth.to_numpy(float)[:, None]
                codes = pd.factorize(G.stratum.astype(str))[0]
                pos = np.argsort(codes[:, None] + rng.random(v.shape), axis=0)
                base = np.argsort(codes, kind="stable")
                idx = np.empty_like(pos)
                idx[base] = pos
                G[g] = np.round(v[idx, np.arange(len(g))] * G.depth.to_numpy(float)[:, None])
            u = Unit(G)
            fv = np.array([fmap[d] for d in u.G.donor])
            units[unit][c], host[unit][c] = u, u.R @ fv.real + 1j * (u.R @ fv.imag)
            rows_design.append(dict(unit=unit, cancer=c, patients=u.n))
    R.log("design\n" + pd.DataFrame(rows_design).to_string(index=False))
    allc = sorted({c for v in units.values() for c in v})
    _W.update(units=units, host=host, P=P, n=20 if args.check else R.N_SET, k={c: i for i, c in enumerate(allc)})
    with Pool(args.jobs) as pool:
        res = pool.map(task, [(u, c) for u in units for c in units[u]], chunksize=1)
    by = {(u, c): (o, cm, pm) for u, c, ng, o, cm, pm in res}
    per = [dict(unit=u, cancer=c, patients=units[u][c].n, genes=ng, **{f"{k}_abs": abs(v) for k, v in o.items()},
                **{f"{k}_arg_h": np.angle(v) * 12 / np.pi for k, v in o.items()}) for u, c, ng, o, cm, pm in res]
    rows = []
    for u in units:
        cs_ = list(units[u])
        w = np.array([units[u][c].n for c in cs_], float)
        r = dict(unit=u, cancers=len(cs_), patients=int(w.sum()))
        for k in ("within_given_host", "within", "host"):
            o = pool_val([by[(u, c)][0] for c in cs_], w, k)
            cm = np.array([pool_val([by[(u, c)][1][j] for c in cs_], w, k) for j in range(_W["n"])])
            pm = np.array([pool_val([by[(u, c)][2][j] for c in cs_], w, k) for j in range(_W["n"])])
            z = sum(wi * by[(u, c)][0][k] for wi, c in zip(w, cs_))
            r.update({k: o, f"{k}_arg_h": float(np.angle(z) * 12 / np.pi) if k != "host" else np.nan,
                      f"{k}_comp_q95": float(np.quantile(cm, .95)), f"{k}_comp_pct": float(np.mean(cm < o)),
                      f"{k}_perm_q95": float(np.quantile(pm, .95)), f"{k}_perm_pct": float(np.mean(pm < o))})
        r["H489_pass"] = bool(r["within_given_host"] > max(r["within_given_host_comp_q95"], r["within_given_host_perm_q95"]))
        r["control_pass"] = bool(r["within"] > r["within_comp_q95"])
        rows.append(r)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.set_option("display.width", 250)
    R.log("tests\n" + T.round(3).T.to_string())
    R.log("per cancer\n" + pd.DataFrame(per).round(3).to_string(index=False))
    R.log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
