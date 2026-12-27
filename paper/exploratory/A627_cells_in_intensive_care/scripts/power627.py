"""A627, power before scoring. Real expression; the donors' clock states are exchanged as wholes inside each group, so no real link is read. Planted before any
cleaning: the real programmes of sudden deaths (A624), whole in the sudden deaths, and a known part of them, by the cell type that makes the gene, in the other donors.

    python power627.py [--jobs 6] [--runs 24] [--other icu]      # ../output/power_{icu,slow}{,_runs,_contrast}.csv
"""
import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A624_makers/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlas as T  # noqa: E402
import care as K  # noqa: E402
import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import power612 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"
# case -> part kept by (working cells, all other makers)
CASES = {"none": (0, 0), "all": (1, 1), "even": (.6, .6), "working less": (.4, .8), "a little less": (.5, .7)}
Z = {}


def groups(other, least=50):
    m = X.meta()
    A = D.Atlas()
    S = [t for t in X.organs(m, "sudden", least) if t.info["tissue"] in A.share]
    O = [t for t in X.organs(m, other, least if other == "icu" else 30) if t.info["tissue"] in A.share]
    both = {t.info["tissue"] for t in S} & {t.info["tissue"] for t in O}
    return A, [t for t in S if t.info["tissue"] in both], [t for t in O if t.info["tissue"] in both]


def programme(P: D.Panel):
    """tissue -> 2 x genes, slopes of the real sudden deaths, shrunk by their noise."""
    out = {}
    for i, t in enumerate(P.names):
        b, _, S, v = P.beta(i)
        Si = np.linalg.inv(S)
        n = v * np.trace(Si @ P.hh[i].sum(0) @ Si)
        out[t] = pd.DataFrame(b * np.clip(1 - n / np.maximum(np.sum(b**2, 0), 1e-12), 0, 1), columns=P.genes[i])
    return out


def parts(A, tissue, genes, case):
    """Part of the programme that every gene keeps: mean over its makers."""
    s = A.share[tissue].reindex(genes)
    s = s.T.groupby(lambda c: K.NAME.get(c, c)).sum().T
    work, rest = CASES[case]
    k = np.array([work if K.role(D.MAP_ORGAN[tissue], c) == "working" else rest for c in s.columns])
    return np.where(s.notna().all(1), s.fillna(0).to_numpy() @ k, .5 * (work + rest))


def planted(tissues, rng, beta, keep=None):
    out = []
    for t, (true, read, _) in zip(tissues, W.exchange(tissues, rng)):
        q = t.info["tissue"]
        b = beta[q] if keep is None else beta[q] * parts(Z["A"], q, beta[q].columns, keep)
        out.append(W.planted(t, true, b.to_numpy(), b.columns, [(read, t.info["raw"][1])], size=1.0))
    return out


def run(a):
    seed, case = a
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([627, seed, list(CASES).index(case)])
    P = D.Panel(planted(Z["S"], rng, Z["beta"]), Z["A"], amounts=True, seed=seed)
    Q = D.Panel(planted(Z["O"], rng, Z["beta"], case), Z["A"], amounts=True, seed=seed + 1000)
    C = K.Care(P, Q)
    N, De = C.sums()
    t = K.pool(C.table, N, De, ["role", "cell"]).assign(level="cell")
    u = K.pool(C.table, N, De, ["tissue", "cell"]).assign(level="tissue x cell")
    v = K.pool(C.table, N, De, "role").assign(level="role")
    c, by = K.contrast(C.table, N, De)
    return pd.concat([t, u, v], ignore_index=True).assign(seed=seed, case=case), dict(seed=seed, case=case, **c), by.assign(seed=seed, case=case)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=24)
    ap.add_argument("--other", default="icu")
    ap.add_argument("--cases", nargs="*", default=list(CASES))
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(4)
    Z["A"], Z["S"], Z["O"] = groups(a.other)
    P = D.Panel(Z["S"], Z["A"], amounts=True)
    Z["beta"] = programme(P)
    print(time.strftime("%T"), len(Z["S"]), "tissues", flush=True)
    rows, con, tis = [], [], []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, (r, c, b) in enumerate(pool.imap_unordered(run, [(s, k) for s in range(a.runs) for k in a.cases])):
            rows.append(r), con.append(c), tis.append(b)
            if n % 10 == 0:
                print(time.strftime("%T"), n, c, flush=True)
    r, c = pd.concat(rows, ignore_index=True), pd.DataFrame(con)
    r.to_csv(OUT / f"power_{a.other}_runs.csv", index=False), c.to_csv(OUT / f"power_{a.other}_contrast.csv", index=False)
    pd.concat(tis).to_csv(OUT / f"power_{a.other}_contrast_tissues.csv", index=False)
    g = r.groupby(["case", "level", "role", "tissue", "cell"], dropna=False)
    t = g.agg(kept=("kept", "mean"), sd=("kept", "std"), se=("se", "median"), genes=("genes", "first"), sudden_z=("sudden_z", "median"), seen=("kept", lambda v: np.nan)).reset_index()
    t["seen"] = g.apply(lambda q: float((q.kept / q.se > 1.645).mean())).to_numpy()
    t.to_csv(OUT / f"power_{a.other}.csv", index=False)
    pd.set_option("display.width", 200), pd.set_option("display.max_rows", 200)
    print(t[t.level != "tissue x cell"].drop(columns="tissue").round(3).to_string())
    print(c.assign(z=c.difference / c.se).groupby("case").agg(difference=("difference", "mean"), sd=("difference", "std"), se=("se", "median"), called=("z", lambda z: float((z.abs() > 1.96).mean()))).round(3))
