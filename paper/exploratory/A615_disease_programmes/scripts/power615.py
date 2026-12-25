"""A615, power before scoring: programmes planted in GTEx with donors' states exchanged (as A612), and the same programmes planted in the disease
cohorts with states exchanged between the samples of an arm: no loss; the own part lost by a third in cases; rhythms added in cases, the same in
all cohorts of a disease, a third as strong as the programme.

    python power615.py [--jobs 6] [--runs 40]       # ../output/{power,power_runs}.csv, gate.json
    python power615.py --table                      # table and gate again from power_runs.csv
"""
import argparse
import json
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a615 as D  # noqa: E402
import atlas as T  # noqa: E402
import power612 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT, Z = HERE.parents[1] / "output", {}
CASES = {"no loss": (1, 0), "own part less a third": (2 / 3, 0), "rhythms added": (1, 1)}


def true_state(c, h, rng):
    """States exchanged between the samples of an arm, and a true state that would be read like that (arm by arm)."""
    p, N = np.arange(len(h.case)), c.noise[0]
    for v in np.unique(h.stratum * 2 + h.case):
        k = np.flatnonzero(h.stratum * 2 + h.case == v)
        p[k] = rng.permutation(k)
    read, true = c.h[0][p], np.zeros(c.h[0].shape)
    for a in (h.case, ~h.case):
        true[a] = W.truth(read[a], N, rng)
    return read, true


def run(seed):
    limit_threads(2)
    warnings.filterwarnings("ignore")
    rng, out = np.random.default_rng([6150, seed]), []
    S, genes, organs = Z["sudden"], Z["genes"], Z["organs"]
    beta = W.plant(S, organs, genes, *Z["amp"], rng)
    ex = W.exchange(S, rng)
    size = W.spread(ex)
    con = [W.planted(t, e[0], sum(beta[t.organ]), genes, [(e[1], t.info["raw"][1])], size) for t, e in zip(S, ex)]
    Y = T.yardstick(con, genes, seed)
    ix = pd.Index(genes)
    added = {}
    for c in {h.cls for h in Z["cohorts"]}:
        b = np.zeros((2, len(genes)))
        i, a = rng.choice(len(genes), 150, replace=False), rng.uniform(0, 2 * np.pi, 150)
        b[:, i] = Z["amp"][1] * np.exp(rng.normal(0, .35, 150)) * np.stack([np.cos(a), np.sin(a)])
        added[c] = b
    for case, (own_left, new) in CASES.items():
        E, hs, cs, ks = [], [], [], []
        for h, c0 in zip(Z["cohorts"], Z["contexts"]):
            read, true = true_state(c0, h, rng)
            common, own = T.true_parts(beta, organs, h.organ, Y)
            cols = ix.get_indexer(h.tissue.Y.columns)
            y = h.tissue.Y.to_numpy(np.float32).copy()
            for a, k in ((h.case, own_left), (~h.case, 1)):
                b = common + k * own + (new * added[h.cls] if a is h.case else 0)
                b = np.where(cols >= 0, b[:, np.maximum(cols, 0)], 0) / size
                y[a] += (true[a] @ b).astype(np.float32)
            c = L.Context(T.with_(h.tissue, pd.DataFrame(y, columns=h.tissue.Y.columns)), genes, C.EXCLUDED)
            c.h, c.noise, c.reliability = [c.project(read)], c0.noise, c0.reliability
            E.append(D.terms(h, c, Y, *D.draws(h, 200, [seed])))
            if new or case == "no loss":
                hs.append(h), cs.append(c)
                ks.append([x[0] for x in D.solved([[v[:1] for v in E[-1]]])])
        k = D.pooled(E)
        r = D.log_ratios(k)
        q, n = L.interval(r[:201]), r[201:]
        out.append(dict(seed=seed, case=case, k_common=k[1][0, 0], k_own=k[1][0, 1], ratio_common=np.exp(r[0, 0]), ratio_own=np.exp(r[0, 1]), own_lo=np.exp(q[0, 1]), own_hi=np.exp(q[1, 1]), difference=r[0, 2],
                        p_own=(1 + np.sum(n[:, 1] <= r[0, 1])) / 201, p_difference=(1 + np.sum(n[:, 2] <= r[0, 2])) / 201))
        if cs:
            M = D.new_table(hs, cs, Y, ks, rng, 100)
            size_ = [D.information(h, c) for h, c in zip(hs, cs)]
            out[-1] |= {f"new_{a}": v for a, v in D.within_minus_between(M, [h.cls for h in hs], [h.organ for h in hs], size_, rng, 1000).items()}
    D.log("run", seed, "done")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--table", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.table:
        return table(pd.read_csv(OUT / "power_runs.csv"))
    limit_threads(8)
    Z.update(T.load(groups=(), elsewhere=False))
    Z["amp"] = W.amplitudes()
    hs = [D.cohort(c) for c in D.contrasts(Z["organs"])]
    hs = [h.clean(Z["genes"]) for h in hs if h is not None]
    cs = [D.read_clock(h, C.CLOCK, Z["offset"][h.organ]) for h in hs]
    ok = [D.readable(c, h) for h, c in zip(hs, cs)]
    pd.DataFrame([dict(name=h.name, cls=h.cls, organ=h.organ, cases=int(h.case.sum()), controls=int((~h.case).sum()), genes=len(h.tissue.Y.columns), clock_genes=c.clock_genes, reliability=c.reliability, readable=o, pairs=h.pairs) for h, c, o in zip(hs, cs, ok)]).to_csv(OUT / "readable.csv", index=False)
    Z["cohorts"], Z["contexts"] = [h for h, o in zip(hs, ok) if o], [c for c, o in zip(cs, ok) if o]
    for h, c in zip(Z["cohorts"], Z["contexts"]):
        h.context = None
        c.y = None
    D.log(len(hs), "cohorts,", sum(ok), "with a readable clock in both arms")
    with mp.get_context("fork").Pool(a.jobs, maxtasksperchild=4) as pool:
        R = []
        for x in pool.imap_unordered(run, range(a.runs)):                              # saved after every run
            R += x
            pd.DataFrame(R).to_csv(OUT / "power_runs.csv", index=False)
    table(pd.DataFrame(R))


def table(R):
    g = {k: v for k, v in R.groupby("case")}
    n, o, d = g["no loss"], g["own part less a third"], g["rhythms added"]
    truth = {"no loss": 1, "own part less a third": 2 / 3, "rhythms added": 1}
    rows = [dict(case=c, ratio_own=v.ratio_own.mean(), ratio_common=v.ratio_common.mean(), truth_own=truth[c], coverage=((v.own_lo <= truth[c]) & (v.own_hi >= truth[c])).mean(), called_own=(v.p_own < .05).mean(), called_difference=(v.p_difference < .05).mean(),
                 called_new=(v.new_p < .05).mean() if v.new_p.notna().any() else np.nan, k_common=v.k_common.mean(), k_own=v.k_own.mean()) for c, v in g.items()]
    rows = pd.DataFrame(rows).set_index("case")
    good = lambda a, b: bool((a < .05).mean() >= .8 and T.few(b < .05))                # noqa: E731
    gate = {"H615.1": bool(good(o.p_own, n.p_own) and abs(o.ratio_own.mean() - 2 / 3) <= .1 and rows.coverage.min() >= .9), "H615.2": good(o.p_difference, n.p_difference), "H615.3": good(d.new_p, n.new_p)}
    rows.to_csv(OUT / "power.csv")
    json.dump(gate, open(OUT / "gate.json", "w"), indent=1)
    pd.set_option("display.width", 220)
    print(rows.round(3).to_string())
    print(gate, flush=True)


if __name__ == "__main__":
    main()
