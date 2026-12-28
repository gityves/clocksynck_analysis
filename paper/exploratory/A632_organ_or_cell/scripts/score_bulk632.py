"""A632, part 1, scoring: gene, cell type or organ, learned in sudden deaths and read in donors who died on a ventilator (other people).

    python score_bulk632.py [--jobs 6] [--dry SEED]         # ../output/{bulk_score,bulk_without_organ,bulk_labels}.csv; --dry: donors exchanged on both sides, nothing written
"""
import argparse
import multiprocessing as mp
import time
import warnings

import bulk632 as M
import numpy as np
import pandas as pd

from clocksync.config import limit_threads

D, Q, LABELS, GATE = M.D, M.Q, 199, 17                                                 # tissues that must show their programme again: 5 to 12 of 21 do with donors exchanged, 20 or 21 in planted runs
WIDE = .8                                                                              # errors stated are 1.5 times the scatter of the planted runs (`bulk_power_runs.csv`); at 0.8 of them 0.97 or more of the intervals hold the truth
Z = {}


def row(name, table, groups=20):
    full, se = M.parts(table, range(groups))
    return dict(reading=name, **{k: full[k] for k in ("G", "C", "R")}, **{f"se_{k}": se[k] for k in ("G", "C", "R")}, kept=full["kept"], rows=full["rows"], genes=full["genes"])


def table_of(X, share):
    """The rows of `Across.table` with other makers. share: {tissue: genes x cell types}."""
    cells, t = sorted({k for s in share.values() for k in s}), Z["table"]
    S = np.zeros((len(X.all), len(cells), len(X.P.all)), np.float32)
    for i, n in enumerate(X.all):
        s = share[n].reindex(X.P.all).fillna(0)
        S[i, [cells.index(k) for k in s]] = s.to_numpy(np.float32).T
    a, b, g = t.a.to_numpy(), t.b.to_numpy(), t.gene.to_numpy()
    o, own = np.empty(len(t), np.float32), np.empty(len(t), np.float32)
    for k in np.array_split(np.arange(len(t)), max(len(t) // 20000, 1)):
        A, B = S[a[k], :, g[k]], S[b[k], :, g[k]]
        o[k], own[k] = (A * B).sum(1), (A * A).sum(1)
    return t.assign(o=o, o_self=own)


def labels(seed):
    """C with the makers exchanged between genes of one level and one top share, tissue by tissue (as A624)."""
    limit_threads(1)
    X, rng, share = Z["X"], np.random.default_rng([6321, seed]), {}
    for n in X.all:
        s = X.P.atlas.common[n].reindex(X.P.all).dropna()
        level = X.P.atlas.maps[D.MAP_ORGAN[n]].level.reindex(s.index).max(1)
        b = ((level.rank(pct=True) * 10).astype(int) * 10 + (s.max(1) * 5).astype(int)).to_numpy()
        o, to = (np.lexsort((rng.random(len(b)), b)) for _ in range(2))
        q = np.empty(s.shape, np.float32)
        q[o] = s.to_numpy(np.float32)[to]
        share[n] = pd.DataFrame(q, index=s.index, columns=s.columns)
    return D.components(table_of(X, share))["C"]


def without(o):
    limit_threads(1)
    t, k = Z["table"], np.array([x != o for x in Z["X"].organ])
    r = D.components(t[k[t.a.to_numpy()] & k[t.b.to_numpy()]])
    return dict(without=o, **{x: r[x] for x in ("G", "C", "R", "rows")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--dry", type=int)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0, ctx = time.time(), mp.get_context("fork")
    say = lambda *x: print(f"{time.time() - t0:.0f} s:", *x, flush=True)               # noqa: E731
    keep = lambda t, n: None if a.dry is not None else t.to_csv(M.OUT / n, index=False)      # noqa: E731
    P, A = M.setup(("sudden", "icu"))
    if a.dry is not None:
        rng = np.random.default_rng([6329, a.dry])
        for p in P.values():
            p.set([x[1] for x in Q.W.exchange(p.t, rng)])
    X = M.Across(P["sudden"], P["icu"])
    Z.update(X=X, table=X.table())
    again = Z["table"].groupby("a").keep.first()                                       # share of its programme that a tissue shows again in the other people
    say("tissues learned", len(X.names), "in", len({X.P.organ[X.P.names.index(t)] for t in X.names}), "organs; read", len(P["icu"].names), "; found again in the same organ:", len(again), "median", round(float(again.median()), 2),
        "| gate (at least", GATE, "tissues):", "passes" if len(again) >= GATE else "FAILS, nothing is read")
    keep(again.rename(index=dict(enumerate(X.all))).rename_axis("tissue").reset_index(), "bulk_found_again.csv")
    rows = [row("sudden to ventilated", X.table)]
    r = rows[0]
    say({k: round(v, 3) for k, v in r.items() if k != "reading"})
    check = D.components(table_of(X, X.P.atlas.common))
    say("same table with its own makers rebuilt:", round(check["C"], 3))
    with ctx.Pool(a.jobs) as pool:
        lab = pd.DataFrame(dict(seed=range(LABELS), C=pool.map(labels, range(LABELS))))
        out = pd.DataFrame(pool.map(without, sorted(set(X.organ))))
    keep(lab, "bulk_labels.csv"), keep(out, "bulk_without_organ.csv")
    r["C_low"], r["R_minus_C"] = r["C"] - 1.645 * WIDE * r["se_C"], r["R"] - r["C"]
    r["R_minus_C_low"] = r["R_minus_C"] - 1.645 * WIDE * (r["se_R"] + r["se_C"])
    r["p_makers"], r["C_makers_exchanged"] = float((1 + (lab.C >= r["C"]).sum()) / (len(lab) + 1)), float(lab.C.mean())
    say("makers exchanged:", round(lab.C.mean(), 3), "p", round(r["p_makers"], 4))
    say("without an organ\n", out.round(3).to_string(index=False))
    keep(pd.DataFrame(rows), "bulk_score.csv")
    back = M.Across(P["icu"], P["sudden"])
    rows.append(row("ventilated to sudden", back.table))
    Kp, both = D.Kept(P["sudden"]), [P["sudden"].names.index(t) for t in X.names]
    rows.append(row("sudden, same tissues", lambda without=None: (t := Kp.table(without))[t.a.isin(both) & t.b.isin(both)]))
    keep(pd.DataFrame(rows), "bulk_score.csv")
    say("\n", pd.DataFrame(rows).round(3).to_string(index=False))
    del Kp, back
    T = {g: D.Panel(p.t, A, amounts=True) for g, p in P.items()}
    if a.dry is not None:
        for p in T.values():
            p.set([x[1] for x in Q.W.exchange(p.t, rng)])
    rows.append(row("sudden to ventilated, amounts of the cell types out", M.Across(T["sudden"], T["icu"]).table))
    keep(pd.DataFrame(rows), "bulk_score.csv")
    say("\n", pd.DataFrame(rows).round(3).to_string(index=False))
