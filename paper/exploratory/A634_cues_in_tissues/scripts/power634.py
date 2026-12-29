"""A634, power before scoring. Donors' states exchanged as wholes, no real link is read. Planted: a background day (15 % of the genes, a third common to the organs as in A612) and a
cue in 10, 20 or 40 of the 200 genes that the factor binds most, all at one hour, each with the median daily amplitude of the rhythmic genes of A100 in its organ. (A first planting of
300 genes per cue, as many as all rhythmic genes of a tissue, was always found and says nothing: ../output/first_planting.)
by_hour: p that the reading by the recorded hour of death points the way of the reading by the clock, one-sided, donors exchanged.

    python power634.py [--jobs 6] [--runs 100]        # ../output/{power,power_false}.csv
"""
import argparse
import multiprocessing as mp
import time
import warnings

import cues634 as U  # sets the paths
import numpy as np
import pandas as pd

from clocksync.config import limit_threads

M, Z, SHARE = U.M, {}, .15
CASES = [("none", None, 0, "")] + [("everywhere", f, 1.0, n) for n in (10, 20, 40) for f in (*U.FIVE.values(), "ARNTL")] + [("organ: " + o, f, 1.0, n) for n in (20, 40) for o in ("liver", "muscle", "heart") for f in U.FIVE.values()]


def targets(S, f, kind, rng):
    o = np.argsort(-np.where(S.breadth >= len(S.names) / 2, S.B[:, S.factors.index(f)], -1))
    k = np.zeros(len(S.genes), bool)
    k[rng.choice(o[:200], kind, replace=False)] = True
    return k


def run(job):
    seed, c = job
    limit_threads(1)
    S, (where, f, size, kind) = Z["S"], CASES[c]
    rng = np.random.default_rng([634, seed, c])
    n, ex = len(S.genes), M.Q.W.exchange(S.t, rng)
    hit, u, organ = rng.random(n) < SHARE, M.Q.waves(rng, n), {o: M.Q.waves(rng, n) for o in S.organs}
    t = rng.uniform(0, 2 * np.pi)
    cue = np.outer([np.cos(t), np.sin(t)], targets(S, f, kind, rng)) * size if f else 0
    plus = []
    for i, o in enumerate(S.organ):
        b = (np.sqrt(1 / 3) * u + np.sqrt(2 / 3) * organ[o]) * hit
        if where in ("everywhere", "organ: " + o):
            b = b + cue
        plus.append((ex[i][0], b * 2 * Z["amp"][i] * M.Q.per_state(ex[i][0])))         # `amplitude` gives half of the median
    m, G = S.read([x[1] for x in ex], plus=plus)
    r, noise, p = S.test(m, G, rng, 100)
    out = U.table(S, r, noise, p, seed=seed, case=c)
    mh = S.read([x[2] for x in ex], genes=False, exact=True, plus=plus)[0]             # the same donors' recorded hours (exchange hands them on as e^iwt)
    out["by_hour"] = S.hour(r, mh).ravel()
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=100)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    S = U.Setup()
    Z.update(S=S, amp=M.Q.amplitude(S.P))
    print(f"{time.time() - t0:.0f} s; {len(S.names)} tissues, {len(S.organs)} organs, donors {sorted(len(x) for x in S.P.person)}, genes {len(S.genes)}; state against hour: angle {np.angle(S.turn):.2f}", flush=True)
    print("weight of the organs", dict(zip(S.organs, S.precision.round(2))), flush=True)
    jobs, rows = [(s, k) for s in range(a.runs) for k in range(len(CASES))] + [(s, 0) for s in range(a.runs, 5 * a.runs)], []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows.append(r)
            if n % 200 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
    r = pd.concat(rows)
    r["kind"], r["factor"] = r.reading.str.split(" ").str[0], r.reading.str.split(" ").str[1]
    r.to_parquet(U.D.DATA / "tmp/a634_power_runs.parquet")
    n = r[r.case == 0].assign(where=lambda d: d.pattern.str.split(":").str[0])
    f = n.groupby(["where", "kind"]).p.agg(**{f"p < {a}": (lambda v, a=a: (v < a).mean()) for a in (.05, .01, .001)}).reset_index()
    five = n[n.factor.isin(U.FIVE.values()) & (n.kind != "list")]
    f["any of five, everywhere"] = f.kind.map(five[five["where"] == "everywhere"].groupby(["kind", "seed"]).p.min().lt(.01).groupby("kind").mean())
    f["any of five, any organ"] = f.kind.map(five[five["where"] == "organ"].groupby(["kind", "seed"]).p.min().lt(.01 / len(S.organs)).groupby("kind").mean())
    f.round(4).to_csv(U.OUT / "power_false.csv", index=False)
    print(f.round(4).to_string(index=False), flush=True)
    f = n[n.kind == 'top200'].groupby('where').by_hour.agg(lambda v: (v < .05).mean())
    print('hour check without a cue, p < 0.05:', f.round(3).to_dict(), flush=True)
    out = []
    for k in range(1, len(CASES)):
        where, fac, size, kind = CASES[k]
        g = r[(r.case == k) & (r.pattern == where) & (r.kind != "list")]
        limit = .01 if where == "everywhere" else .01 / len(S.organs)
        for top, h in g.groupby("kind"):
            me = h[h.factor == fac].set_index("seed")
            rank = h.assign(rank=h.groupby("seed").p.rank())[h.factor == fac].set_index("seed")["rank"]
            out.append(dict(planted=where, truth=kind, size=size, factor=fac, reading=top, runs=len(me), one=(me.p < .05).mean(), five=(me.p < limit).mean(), all156=(me.p < .05 / 156).mean(), first=(rank == 1).mean(), hour_too=((me.p < limit) & (me.by_hour < .05)).mean()))
    o = pd.DataFrame(out)
    o.round(3).to_csv(U.OUT / "power.csv", index=False)
    print(o.groupby(["planted", "truth", "size", "reading"])[["one", "five", "all156", "first", "hour_too"]].mean().round(2).to_string(), "\n", o[o.reading == "top200"].round(2).to_string(index=False), flush=True)
