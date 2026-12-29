"""A633, why a cue is not found in the cells: noise by source, gain from weighting organs by precision, and a check with very large cues. Planted runs only, no real link is read.

    python noise633.py [--jobs 6] [--runs 12]        # ../output/tophits_noise.csv, printed: planted cues of size 0 to 16, plain and weighted mean over organs
"""
import multiprocessing as mp
import pickle
import sys
import warnings

import tophits633 as T  # sets the paths
import numpy as np
import pandas as pd

from clocksync.config import limit_threads

FS = ("NR3C1", "HSF1", "SREBF1", "ARNTL")
T.CASES = [(None, None, 0, "")] + [(T.W.EVERY, f, s, "sharp") for s in (2., 4., 8., 16.) for f in FS]


class Weighted(T.Patterns):
    """Rows (organs) weighted by precision."""

    def fit(self, null):
        self.g = {}
        for p in self.M:
            v = np.nanmean(np.abs(self.rows(null, p)) ** 2, 0)
            self.g[p] = np.where(np.isfinite(v) & (v > 0), 1 / v, 0)
        return self

    def size(self, a, p):
        g = self.g[p]
        return np.abs((np.nan_to_num(self.rows(a, p)) * g).sum(-2) / g.sum(-2))


def job(j):
    out = []
    for name in ("plain", "weighted"):
        T.Z["E"], T.Z["sd"] = T.Z["both"][name]
        r = T.run(j)
        out.append(r[r.pattern == T.W.EVERY].assign(mean=name))
    return pd.concat(out)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 6
    runs = int(sys.argv[sys.argv.index("--runs") + 1]) if "--runs" in sys.argv else 12
    limit_threads(jobs)
    with open(T.D.DATA / "tmp/a633_setup.pkl", "rb") as h:
        d = pickle.load(h)
    S, states = d["S"], d["states"]
    T.sets(S)
    rng = np.random.default_rng(6330)
    null = np.stack([S.slopes(states, S.orders(rng)) for _ in range(400)])
    sd = np.sqrt(null.var(0).mean(1))
    E, V = T.Patterns(S, sd), Weighted(S, sd).fit(null)
    keep = [T.W.EVERY]
    for e in (E, V):
        e.M = {p: e.M[p] for p in keep}
    T.Z.update(S=S, states=states, amp=d["amp"], both={n: (e, {p: e.size(null, p) for p in keep}) for n, e in (("plain", E), ("weighted", V))})
    # noise of the mean over organs: donors exchanged; gene to gene scatter of that noise: genes exchanged within one exchange of donors
    _, G = S.slopes(states, S.orders(rng), genes=True)
    N = S.by_genes(G, rng, 99)
    k = [n.startswith("raw") for n in S.names]
    rows = [dict(mean=n, organs=len(e.where[T.W.EVERY]), donors_ms=np.median((sdn[T.W.EVERY] ** 2).mean(0)[k]), genes_ms=np.median((e.size(N, T.W.EVERY) ** 2).mean(0)[k])) for n, (e, sdn) in T.Z["both"].items()]
    r = pd.DataFrame(rows)
    r["donors_over_genes"] = r.donors_ms / r.genes_ms
    r.to_csv(T.D.OUT / "tophits_noise.csv", index=False)
    print(r.round(3).to_string(index=False), flush=True)
    with mp.get_context("fork").Pool(jobs) as pool:
        r = pd.concat(pool.imap_unordered(job, [(s, c) for s in range(runs) for c in range(len(T.CASES))]))
    r.to_parquet(T.D.DATA / "tmp/a633_noise_runs.parquet")
    r["kind"] = r.reading.str.split(" ").str[0]
    r = r[r.kind == "raw"]
    r["rank"] = r.groupby(["mean", "case", "seed"]).p.rank()
    print("false calls", r[r.case == 0].groupby("mean").p.agg(lambda v: (v < .05).mean()).to_dict())
    r["size"], r["me"] = r.case.map({i: c[2] for i, c in enumerate(T.CASES)}), r.reading == "raw " + r.case.map({i: str(c[1]) for i, c in enumerate(T.CASES)})
    m = r[r.me]
    print(m.groupby(["mean", "size"]).agg(runs=("p", "size"), z=("z", "median"), nominal=("p", lambda v: (v < .05).mean()), family=("p", lambda v: (v < .05 / 156).mean()), rank=("rank", "median"), first=("rank", lambda v: (v == 1).mean())).round(2).to_string(), flush=True)
