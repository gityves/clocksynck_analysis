"""A630, post hoc: do two kinds of supporting cell agree in humans when they are read in different people who died in the same way?

H630.2 took one kind of cell from sudden deaths and the other from intensive care (other people, but also another manner of death). Here both kinds come from the same
manner of death and from two halves of its donors, as the registered test did in mice (`agree.reading`, no animal in both kinds). Written after H630.1 and H630.2 were
scored. An organ whose genes are read with more noise can look quiet in both halves, so the false calls are counted first: planted runs in which the sizes of the kinds
of cell have nothing in common.

    python post630_halves.py [--jobs 6] [--runs 40]      # ../output/post_halves{,_power}.csv: how often agreement is called (3 splits, 999 exchanges), then the real reading
    python post630_halves.py null                        # ../output/post_halves_null.csv: nothing in common, read exactly as the real data (6 splits, 9,999 exchanges)
"""
import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import agree as A  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402

SPLITS, WHAT = 6, "one kind of cell in one half of the donors, the other in the other half"


def halves(G, M, n, rng, splits=SPLITS):
    """{manner of death: one value per exchange, mean over the splits}."""
    perms = [A.Q.exchanges(len(M.organs), n, rng) for _ in M.cells]
    T = {k: 0.0 for k in G}
    for r in range(splits):
        a, b = (A.curves_of(G, M, (r, j)) for j in (0, 1))
        for s, k in enumerate(G):
            T[k] = T[k] + A.pairs(a[s], b[s], perms) / splits
    return T


def run(job):
    seed, common, scatter, n, splits = job
    limit_threads(1)
    z = A.P.Z["gtex"]
    rng = np.random.default_rng([630, 2, seed, int(10 * common), list(A.P.SCATTER).index(scatter)])
    b = A.slopes(z, common, scatter, rng)
    for k, g in z["G"].items():
        g.set([(e[0], e[1]) for e in A.P.W.exchange(g.P.t, rng)], b[k], z["tissue"][k])
    T = halves(z["G"], z["M"], n, rng, splits)
    for g in z["G"].values():
        g.set()
    return [dict(seed=seed, common=common, scatter=scatter, donors=k, p=A.read(t)) for k, t in T.items()]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="?", choices=["both", "null"], default="both")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0, rows = time.time(), []
    A.P.setup("gtex")
    if a.what == "null":
        todo = [(k, 0.0, s, 9999, SPLITS) for k in range(a.runs) for s in A.P.SCATTER]
    else:
        todo = [(k, c, s, 999, 3) for k in range(a.runs) for s in A.P.SCATTER for c in (0.0, .5)]
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, todo)):
            rows += r
            if n % 20 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(todo)}", flush=True)
    p = pd.DataFrame(rows)
    if a.what == "null":
        p.to_csv(A.OUT / "post_halves_null.csv", index=False)
        real = pd.read_csv(A.OUT / "post_halves.csv").set_index("donors").p
        print(p.groupby(["donors", "scatter"]).p.agg(["size", lambda v: (v < .05).mean(), lambda v: (v < .01).mean(), lambda v: (v < .001).mean(), "min"]).to_string())
        print({k: f"{(v.p <= real[k]).sum()} of {len(v)} planted runs reach the real p {real[k]}" for k, v in p.groupby("donors")}, f"\n{time.time() - t0:.0f} s")
        sys.exit()
    p = p.assign(found=p.p < .05).groupby(["donors", "common", "scatter"]).agg(runs=("p", "size"), found=("found", "mean"), lowest=("p", "min")).reset_index()
    p.to_csv(A.OUT / "post_halves_power.csv", index=False)
    print(p.round(3).to_string())
    z = A.P.Z["gtex"]
    T = halves(z["G"], z["M"], 9999, A.S.rng(630, 2))
    r = pd.DataFrame([dict(donors=k, what=WHAT, p=A.read(t)) for k, t in T.items()])
    r.to_csv(A.OUT / "post_halves.csv", index=False)
    print(r.to_string(), f"\n{time.time() - t0:.0f} s")
