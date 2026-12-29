"""A634, scoring as registered.

    python score634.py [--dry SEED] [--sets N]     # ../output/{cues,factors,companions}.csv, control.json; --dry: donors exchanged once, nothing written

cues        the five factors and BMAL1, every pattern: size, angle, p, Holm, recorded hour, size over BMAL1's
factors     all readings (156 factors x three depths, lists of known targets), p, q
companions  other gene sets in the place of the clock (A615: processes, targets of factors): evidence = size^2 over its noise with donors exchanged, read alike for clock and sets
"""
import argparse
import json
import sys
import time
import warnings

import cues634 as U  # sets the paths
import numpy as np
import pandas as pd

from clocksync.config import limit_threads

sys.path.insert(0, str(U.EXP / "A615_disease_programmes/scripts"))
import a615 as A15  # noqa: E402

M = U.M
BMAL1, EXCHANGES = "top200 ARNTL", 200


def holm(p):
    return M.Q.holm_(p)


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


def evidence(S, tables, k, rng):
    """tables: one Series (donor -> complex state) per tissue. Evidence of the readings `k`: patterns x readings."""
    donors = np.unique(np.concatenate([np.asarray(t.index) for t in tables]))
    X = np.zeros((len(tables), len(donors)), complex)
    for i, t in enumerate(tables):
        X[i, np.searchsorted(donors, t.index)] = t.to_numpy() - t.mean()
    at = [np.searchsorted(donors, p) for p in S.P.person]
    ok = [(a < len(donors)) & (donors[np.minimum(a, len(donors) - 1)] == p) for a, p in zip(at, S.P.person)]

    def one(order):
        m = []
        for i in range(len(tables)):
            v = np.where(ok[i], X[i][order[np.minimum(at[i], len(donors) - 1)]], 0)
            z = S.ops(i, U.L.two(v), exact=True) @ S.yW[i][:, k]
            m.append(z[0] + 1j * z[1])
        return np.abs(S.K @ np.stack(m)) ** 2
    own = np.arange(len(donors))
    return one(own) / np.mean([one(rng.permutation(own)) for _ in range(EXCHANGES)], 0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", type=int)
    ap.add_argument("--sets", type=int, default=99)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(8)
    t0, dry = time.time(), a.dry is not None
    S = U.Setup(nulls=200 if dry else 2000)
    rng = np.random.default_rng(6340 if not dry else [6341, a.dry])
    if dry:
        ex = M.Q.W.exchange(S.t, rng)
        states, hours = [x[1] for x in ex], [x[2] for x in ex]
    else:
        states, hours = [U.L.two(t.states[0][0]) for t in S.t], [t.states[1][0] for t in S.t]
    m, G = S.read(states)
    r, noise, p = S.test(m, G, rng, 200 if dry else 2000)
    mh = S.read(hours, genes=False, exact=True)[0]
    t = U.table(S, r, noise, p, p_hour_same_way=0.0)
    t["p_hour_same_way"] = S.hour(r, mh).ravel()
    t["p_hour_alone"] = np.exp(-np.abs(S.K @ mh) ** 2 / S.hours).ravel()
    t["q"] = t.groupby(["pattern", t.reading.str.split(" ").str[0]]).p.transform(bh)
    t["peak_h"] = np.mod(t.angle / U.C.W24, 24)                                      # hour of the clock state's frame (peak time of the targets)
    name = {f"top200 {f}": c for c, f in U.FIVE.items()}
    c = t[t.reading.isin([*name, BMAL1])].assign(cue=lambda d: d.reading.map(name).fillna("control: BMAL1"))
    five = c.reading != BMAL1
    every = c.pattern == "everywhere"
    for w in (five & every, five & ~every):
        c.loc[w, "p_holm"] = holm(c[w].p)
    b = c[~five].set_index("pattern")["size"]
    c["over_bmal1"] = c["size"] / c.pattern.map(b)
    control = float(c[~five & every].p.iloc[0])
    print(f"{time.time() - t0:.0f} s; control, BMAL1 everywhere: p {control:.2g}", flush=True)
    pd.set_option("display.width", 220, "display.max_rows", 200)
    show = ["pattern", "cue", "size", "noise", "p", "p_holm", "p_hour_same_way", "p_hour_alone", "peak_h", "over_bmal1"]
    print(c[every][show].round(4).to_string(index=False), "\n", c[five & ~every].sort_values("p")[show].head(12).round(4).to_string(index=False), flush=True)
    print(t[(t.pattern == "everywhere") & (t.q < .1)].sort_values("p")[["reading", "size", "p", "q", "peak_h"]].round(5).to_string(index=False), flush=True)
    if not dry:
        c.drop(columns="q").to_csv(U.OUT / "cues.csv", index=False)
        t.to_csv(U.OUT / "factors.csv", index=False)
        json.dump(dict(control_p=control, control=control < .05), open(U.OUT / "control.json", "w"))
    # other gene sets in the place of the clock
    k = np.array([S.readings.index(x) for x in [*name, BMAL1]])
    meta = M.X.meta()
    if dry:
        clock = [pd.Series(v[:, 0] + 1j * v[:, 1], index=q) for v, q in zip(states, S.P.person)]
    else:
        clock = [x.info["raw"][0] for x in S.t]
    e0 = evidence(S, clock, k, rng)
    rows = [pd.DataFrame(e0, columns=[*name, BMAL1]).assign(pattern=S.where, set="clock")]
    target = {S.readings[j]: set(S.genes[np.any([w[:, j] > 0 for w in S.W], 0)]) for j in k}
    sets = A15.companions(S.t, S.genes)
    print(f"{time.time() - t0:.0f} s: {len(sets)} sets", flush=True)
    for n, w in enumerate(sets[:a.sets]):
        body = M.X.Body("sudden", meta, genes=w)
        T = [body.outside(x)[0] for x in S.names]
        if any(len(x) < 50 for x in T):
            continue
        e = evidence(S, T, k, rng)
        for j, x in enumerate([*name, BMAL1]):                                         # a set made of the factor's own targets says nothing about it
            if len(target[x] & set(w.genes)) >= 5 or w.name == "targets of " + x.split(" ")[1]:
                e[:, j] = np.nan
        rows.append(pd.DataFrame(e, columns=[*name, BMAL1]).assign(pattern=S.where, set=w.name))
        if n % 10 == 0:
            print(f"{time.time() - t0:.0f} s: set {n + 1}, {w.name}", flush=True)
    e = pd.concat(rows)
    if not dry:
        e.to_csv(U.OUT / "companions.csv", index=False)
    x = e.melt(["pattern", "set"], var_name="reading", value_name="evidence")
    o = x[x.set == "clock"].set_index(["pattern", "reading"]).evidence
    z = x[(x.set != "clock") & x.evidence.notna()]
    z = z.assign(reach=z.evidence.to_numpy() >= o.loc[list(zip(z.pattern, z.reading))].to_numpy()).groupby(["pattern", "reading"]).agg(sets=("reach", "size"), reach=("reach", "sum"))
    z["p"] = (1 + z.reach) / (1 + z.sets)
    z["evidence"] = o
    print(z.loc["everywhere"].round(3).to_string(), f"\n{time.time() - t0:.0f} s", flush=True)
    if not dry:
        z.reset_index().to_csv(U.OUT / "companions_p.csv", index=False)
