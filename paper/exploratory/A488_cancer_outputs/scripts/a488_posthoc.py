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


def partials(h, wfO, f):
    kA, kB = R.zstate(h, BASE, "A"), R.zstate(h, BASE, "B")
    oA, oB = R.zstate(h, wfO, "A"), R.zstate(h, wfO, "B")
    own = (R.ccorr(resid(oB, f), resid(kA, f)) + R.ccorr(resid(oA, f), resid(kB, f))) / 2
    host = (R.ccorr(resid(oB, kA), resid(f, kA)) + R.ccorr(resid(oA, kB), resid(f, kB))) / 2
    return dict(own_given_host=own, host_given_own=host)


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
            f = np.array([fmap[d] for d in h.a.index])
            halves[unit][c], host[unit][c] = h, h.R @ f.real + 1j * (h.R @ f.imag)
    allc = sorted({c for u in halves.values() for c in u})
    R._W.update(halves=halves, host=host, P=P, n_set=R.N_SET, k={c: i for i, c in enumerate(allc)})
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


if __name__ == "__main__":
    main()
