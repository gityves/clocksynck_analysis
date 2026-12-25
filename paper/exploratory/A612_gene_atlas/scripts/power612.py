"""A612, power before scoring. Real expression, clock states exchanged between donors (no real link is read), planted programmes at half the daily
amplitude of the rhythmic genes of A100: 450 genes per organ as there (453 on average), 150 of them common to the organs.

    python power612.py [--jobs 6] [--runs 40] [--first 40]       # ../output/{power,power_runs}.csv, gate.json; first: first seed
    python power612.py --table                      # table and gate again from power_runs.csv
"""
import argparse
import json
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlas as T  # noqa: E402
import contexts as X  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT = HERE.parents[1] / "output"
Z = {}


def amplitudes():
    """Half the median daily amplitude of A100's rhythmic genes, per organ (others: median over organs)."""
    t = pd.read_csv(HERE.parents[3] / "results/figure_3/output/gtex_cues/a100_rhythmic_pairs.csv.gz")
    a = t.assign(organ=t.tissue.map(X.organ)).groupby("organ").amp_fast.median() / 2
    return a.to_dict(), float(a.median())


def truth(read, noise, rng):
    """A true state that would be read like `read` (n x 2) with that covariance of the error."""
    x = read - read.mean(0)
    R = np.cov(x.T)
    e, w = np.linalg.eigh(R - noise)
    S = (w * np.maximum(e, .02 * np.trace(R))) @ w.T
    B = S @ np.linalg.inv(S + noise)
    e, w = np.linalg.eigh(S - B @ S)
    return x @ B.T + rng.standard_normal(x.shape) @ (w * np.sqrt(np.maximum(e, 0))).T


def exchange(tissues, rng):
    """Donors' states exchanged as wholes (all organs of a donor together). Per tissue: true state, state as read, hour as a state; the reading's
    error is drawn from its known covariance."""
    donors = np.unique(np.concatenate([t.info["raw"][0].index for t in tissues]))
    to = dict(zip(donors, rng.permutation(donors)))
    z = dict(zip(donors, rng.standard_normal((len(donors), 2))))
    hour = {p: u for t in tissues if len(t.states) > 1 for p, u in zip(t.person, t.states[1][0])}
    out = []
    for t in tissues:
        raw, noise = t.info["raw"]
        v = L.two(raw.to_numpy())
        S_raw = np.cov(v.T)
        e, w = np.linalg.eigh(S_raw - noise)
        S = (w * np.maximum(e, .02 * np.trace(S_raw))) @ w.T
        at = raw.index.get_indexer([to[p] for p in t.person])
        at[at < 0] = rng.integers(0, len(v), (at < 0).sum())
        read, who = v[at] - v.mean(0), raw.index[at]
        B = S @ np.linalg.inv(S + noise)
        e, w = np.linalg.eigh(S - B @ S)
        true = read @ B.T + np.array([z[p] for p in who]) @ (w * np.sqrt(np.maximum(e, 0))).T
        out.append((true, read, np.array([hour.get(p, 0) for p in who])))
    return out


def plant(tissues, organs, genes, amp, other, rng, n_common=150, n_own=300):
    """organ -> (common, own), each 2 x genes; common genes and hours are the same in all organs."""
    genes = pd.Index(genes)
    here = {o: np.any([genes.isin(t.Y.columns) for t in tissues if t.organ == o], 0) for o in organs}
    often = np.flatnonzero(np.mean([here[o] for o in organs], 0) >= .8)
    P, wave = {}, lambda k, n: (rng.choice(k, n, replace=False), np.exp(rng.normal(0, .35, n)) * np.stack([np.cos(h := rng.uniform(0, 2 * np.pi, n)), np.sin(h)]))      # noqa: E731
    base = np.zeros((2, len(genes)))
    i, v = wave(often, n_common)
    base[:, i] = v
    for o in organs:
        own = np.zeros_like(base)
        i, v = wave(np.flatnonzero(here[o]), n_own)
        own[:, i] = v
        P[o] = (amp.get(o, other) * base * here[o], amp.get(o, other) * own)
    return P


def spread(ex):
    """Mean spread of the true states of tissues: turns a daily amplitude into one per unit of the state."""
    return np.mean([np.sqrt(np.trace(np.cov(e[0].T))) for e in ex])


def planted(t, true, beta, genes, states, size=None):
    """Tissue t with the programme beta (2 x genes) moved by the true state (per `size` of it; None: its spread in t), and the states given."""
    b = pd.DataFrame(beta, columns=genes).reindex(columns=t.Y.columns).fillna(0).to_numpy()
    v = true - true.mean(0)
    return T.with_(t, t.Y + (v @ b / (size or np.sqrt(np.trace(np.cov(v.T))))).astype(np.float32), states)


def run(seed):
    limit_threads(2)
    warnings.filterwarnings("ignore")
    rng, out = np.random.default_rng([6120, seed]), []
    S, ICU, genes, organs = Z["sudden"], Z["icu"], Z["genes"], Z["organs"]
    beta = plant(S, organs, genes, *Z["amp"], rng)
    for case in ("not time", "time"):                                                  # H612.1
        ex = exchange(S, rng)
        if case == "not time":                                                         # genes follow what is left of the state once the hour is out
            out_hour = lambda v, u: v - (D := np.c_[np.ones(len(v)), L.two(u)]) @ np.linalg.lstsq(D, v, rcond=None)[0]      # noqa: E731
            ex = [(out_hour(t, u), r, u) for t, r, u in ex]
        size = spread(ex)
        con = [planted(t, e[0], sum(beta[t.organ]), genes, [(e[1], t.info["raw"][1]), (e[2], None)], size) for t, e in zip(S, ex)]
        Ys = T.yardsticks(con, genes, seed)
        r = T.time_check(Ys, L.Draws(200, T.GROUPS, T.SPLITS, rng))
        out.append(dict(seed=seed, test="H612.1", case=case, **{f"{k}_{q}": v for k, x in r.items() for q, v in zip(("est", "lo", "hi"), x)}))
    Y, draws = Ys[0], L.Draws(200, T.GROUPS, T.SPLITS, rng)
    v, parts = T.share_common(Ys, organs, draws), []                                    # share of the common part (estimate, not a test)
    for i, o in enumerate(organs):
        P = np.mean([y.P[:, 0, i, 2].mean(0) for y in Ys], 0)
        parts.append([np.sum(P * b) for b in T.true_parts(beta, organs, o, Y)])
    parts = np.array(parts + [np.sum(parts, 0)])
    out += [dict(seed=seed, test="share", case=o, est=v[0, i], lo=lo, hi=hi, truth=parts[i, 0] / parts[i].sum()) for i, (o, lo, hi) in enumerate(zip([*organs, "all"], *L.interval(v)))]
    for case, kc, ko in (("equal", .6, .6), ("own less", .7, .4)):                       # H612.3
        con = []
        for t, e in zip(ICU, exchange(ICU, rng)):
            common, own = T.true_parts(beta, organs, t.organ, Y)
            con.append(planted(t, e[0], kc * common + ko * own, genes, [(e[1], t.info["raw"][1])], size))
        out.append(dict(seed=seed, test="H612.3", case=case, truth_common=kc, truth_own=ko, **T.kept(T.contexts_of(con, genes), Ys, 200, rng)))
    for name, tissues in Z["elsewhere"].items():                                        # H612.2
        for case, ko in (("own part kept", .5), ("common part only", 0)):
            con = []
            for t in tissues:
                common, own = T.true_parts(beta, organs, t.organ, Y)
                h, noise = L.two(t.states[0][0])[rng.permutation(len(t.person))], t.states[0][1]
                con.append(planted(t, h if noise is None else truth(h, noise, rng), common + ko * own, genes, [(h, noise)], size))
            con = T.contexts_of(con, genes)
            r = T.same_organ(con, Y, rng, 2000, any_label=name == "living")
            out.append(dict(seed=seed, test="H612.2", case=f"{name}, {case}", est=r["difference"], p=r["p"], truth_common=1, truth_own=ko, **T.kept(con, Y, 200, rng)))
    T.log("run", seed, "done")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=7)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--first", type=int, default=40)                                   # runs 0 to 39 showed that the yardstick's error was too small
    ap.add_argument("--table", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.table:
        return table(pd.read_csv(OUT / "power_runs.csv"))
    limit_threads(8)
    Z.update(T.load())
    Z["amp"] = amplitudes()
    T.log("planted amplitude", {k: round(v, 3) for k, v in Z["amp"][0].items()}, "others", round(Z["amp"][1], 3))
    with mp.get_context("fork").Pool(a.jobs, maxtasksperchild=4) as pool:
        R = []
        for x in pool.imap_unordered(run, range(a.first, a.first + a.runs)):                              # saved after every run
            R += x
            pd.DataFrame(R).to_csv(OUT / "power_runs.csv", index=False)
    R = pd.DataFrame(R)
    table(R)


def table(R):
    rows, gate = T.summary(R)
    rows.to_csv(OUT / "power.csv", index=False)
    json.dump(gate, open(OUT / "gate.json", "w"), indent=1)
    pd.set_option("display.width", 220)
    print(rows.round(3).to_string(index=False))
    print(gate, flush=True)


if __name__ == "__main__":
    main()
