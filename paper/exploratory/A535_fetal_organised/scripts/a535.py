"""A535: organised clock-plane variance (R1) of the five fetal compartments against a GTEx hospital-hours reference.

Registered in paper/docs/registered_experiments.md ("A535"). The fetal stage-1 tables are captured exactly as compass passes
them (A502 `capture`, A478 loaders, paper mode). Per compartment: R1 and p1 (`clocksync.organised`, 2,000 draws within
strata), the core loop (without PER1, PER2, NR1D1) as a sensitivity, and 100 matched + 100 responsive companion sets
(reported, not used for the call). Reference: GTEx deaths at 08-18 h (A534 loader and Hardy fallback), 200 subsamples per
tissue at each fetal n. GTEx output is aggregate only (per tissue x n quantiles and rates).

    python a535.py [--jobs 4]  -> output/{fetal,gtex_reference,calls}.csv
"""
from __future__ import annotations

import argparse
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP.parent))  # paper/ (common)
sys.path.insert(0, str(EXP / "A502_fetal_likelihood" / "scripts"))
sys.path.insert(0, str(EXP / "A534_organised" / "scripts"))
from clocksync import stages as G  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.organised import organised_variance  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import gtex  # noqa: E402
from common.development import log_mean  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_PERM, N_PERM_REF, N_PERM_C, N_SETS, N_SUB, ALPHA = 535, 2000, 1000, 200, 100, 200, 0.05
TRIO = ("PER1", "PER2", "NR1D1")


def design(t: pd.DataFrame):
    """Counts, depth, one-hot strata Z and stratum codes of one captured table."""
    q = pd.factorize(t["stratum"])[0] if "stratum" in t else np.zeros(len(t), int)
    Z = np.eye(q.max() + 1)[q] if q.max() > 0 else None
    return t.reset_index(drop=True), t.depth.to_numpy(float), Z, q


def fetal():
    import a502
    rows = []
    for run in ("e2b_fetal", "fetal_adrenal"):
        t, wf = a502.capture(run)
        for i, (k, tk) in enumerate(t.groupby("compartment", sort=True)):
            c, d, Z, q = design(tk)
            r = organised_variance(c, d, wf, Z, strata=q, n_perm=N_PERM, rng=np.random.default_rng([SEED, i, 0]))
            rc = organised_variance(c, d, wf.drop(list(TRIO)), Z, strata=q, n_perm=N_PERM,
                                    rng=np.random.default_rng([SEED, i, 1]))
            row = dict(run=run, compartment=k, n=len(tk), R1=r.R1, p1=r.p1, R1_core=rc.R1, p1_core=rc.p1)
            rng = np.random.default_rng([SEED, i, 2])
            lm = log_mean(c.drop(columns=["resection", "compartment", "stratum", "depth"], errors="ignore"), d)
            for kind in ("matched", "responsive"):
                v = [organised_variance(c, d, w, Z, strata=q, n_perm=N_PERM_C, rng=rng).R1
                     for w in pseudo_waveforms(lm, N_SETS, rng, wf, kind)]
                row[f"comp_{kind}_q50"], row[f"comp_{kind}_q95"] = np.quantile(v, [0.5, 0.95])
                row[f"comp_{kind}_frac_ge"] = float(np.mean(np.array(v) >= r.R1))
            rows.append(row)
            print(run, k, {a: round(b, 4) for a, b in row.items() if isinstance(b, float)}, flush=True)
    return pd.DataFrame(rows)


def reference(args):
    """R1 / p1 quantiles of 200 GTEx 08-18 h subsamples of one tissue at one n (aggregate only)."""
    from a534_calibrate import WF, design as gdesign, pool_of
    from a534_inventory import TISSUES
    key, n = args
    limit_threads(1)
    warnings.filterwarnings("ignore")
    ti = list(TISSUES).index(key)
    pb, don = gtex.load([TISSUES[key]], hardy=(0, 1, 2, 3, 4))
    counts = pb.set_index("donor").drop(columns=["compartment", "depth"])
    depth = pb.depth.to_numpy(float)
    dn = don.loc[counts.index]
    pool, mode = pool_of(dn, n, True)
    if pool is None:
        return dict(tissue=key, n=n, hardy_mode=mode)
    r1, p1 = [], []
    for k in range(N_SUB):
        rng = np.random.default_rng([SEED, 1, ti, n, k])
        c, d, Z, h = gdesign(counts, depth, dn.hardy.to_numpy(), rng.choice(pool, n, replace=False), mode)
        r = organised_variance(c, d, WF, Z, strata=h, n_perm=N_PERM_REF, rng=rng)
        r1.append(r.R1)
        p1.append(r.p1)
    r1, p1 = np.array(r1), np.array(p1)
    return dict(tissue=key, n=n, hardy_mode=mode, n_sub=N_SUB, R1_q05=np.quantile(r1, 0.05),
                R1_med=np.median(r1), R1_q95=np.quantile(r1, 0.95), share_p1=float(np.mean(p1 < ALPHA)), R1_all=r1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    fe = fetal()
    from a534_inventory import TISSUES
    tasks = [(t, int(n)) for n in sorted(fe.n.unique()) for t in TISSUES]
    with Pool(a.jobs) as p:
        ref = p.map(reference, tasks)
    pooled = {}
    for r in ref:
        if "R1_all" in r:
            pooled.setdefault(r["n"], []).append(r.pop("R1_all"))
    refdf = pd.DataFrame(ref)
    refdf.to_csv(OUT / "gtex_reference.csv", index=False)
    fe["p1_bh"] = G.bh(fe.p1.to_numpy(float))
    calls = []
    for _, r in fe.iterrows():
        allr = np.concatenate(pooled.get(r.n, [np.array([np.nan])]))
        sub = refdf[(refdf.n == r.n) & refdf.share_p1.notna()]
        q05, det = np.nanquantile(allr, 0.05), float(sub.share_p1.median())
        if r.p1_bh < ALPHA:
            call = "adult size" if r.R1 >= q05 else "organised, smaller than adult"
        else:
            call = "not detected" if det >= 0.8 else "not decided"
        calls.append(dict(compartment=r.compartment, n=r.n, R1=r.R1, p1_bh=r.p1_bh, adult_pooled_q05=q05,
                          adult_pooled_q50=np.nanquantile(allr, 0.5), adult_pooled_q95=np.nanquantile(allr, 0.95),
                          n_tissues=len(sub), adult_detection=det, call=call))
    fe.to_csv(OUT / "fetal.csv", index=False)
    pd.DataFrame(calls).to_csv(OUT / "calls.csv", index=False)
    print(pd.DataFrame(calls).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
