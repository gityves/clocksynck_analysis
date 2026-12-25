"""A617, power before scoring: programmes planted in GTEx with donors' states exchanged (as A612), and planted in the biopsies of the trials with states
exchanged between the biopsies of an arm, so that no real link is read. The skin's own part: gone in plaques before treatment, and after it as CASES says.

    python power617.py [--jobs 6] [--runs 40] [--strength 1 .4]       # ../output/{power,power_runs}.csv, gate.json
    python power617.py --table                                      # table and gate again from power_runs.csv
"""
import argparse
import json
import multiprocessing as mp
import warnings

import a617 as M
import numpy as np
import pandas as pd
import power612 as W
import power615 as P

from common import gene_link as L

D, T, C, OUT, Z = M.D, M.T, M.C, M.OUT, {}
AFTER = {"no return": (0, 0, 0, 0), "half return": (.5, 0, 0, 0), "full return": (1, 0, 0, 0), "second visit": (.5, 0, .5, 0)}      # own part kept: arms of a617.ARMS
BEFORE = {"all lost": (0, 1), "half lost": (.5, 1), "nothing lost": (1, 1)}             # plaque, uninvolved
SETS = {"all trials": lambda s: True, "PSORT": lambda s: s.bundle == M.PSORT}


def planted(h, c0, state, arms, kept, common, own, size, genes):
    """Cohort with the programme planted in every arm: expression as measured plus true state x (common + kept x own)."""
    read, true = state
    col = pd.Index(genes).get_indexer(h.tissue.Y.columns)
    y = h.tissue.Y.to_numpy(np.float32).copy()
    for a, k in zip(arms, kept):
        y[a] += (true[a] @ np.where(col >= 0, (common + k * own)[:, np.maximum(col, 0)], 0) / size).astype(np.float32)
    c = L.Context(T.with_(h.tissue, pd.DataFrame(y, columns=h.tissue.Y.columns)), None, C.EXCLUDED, axes_from=genes)
    c.h, c.noise, c.reliability = [c.project(read)], c0.noise, c0.reliability
    return c


def run(job, n=200):
    seed, strength = job
    M.limit_threads(2)
    warnings.filterwarnings("ignore")
    rng, out = np.random.default_rng([6170, seed, int(100 * strength)]), []
    S, genes, organs, (amp, other) = Z["sudden"], Z["genes"], Z["organs"], Z["amp"]
    beta, ex = W.plant(S, organs, genes, {k: strength * v for k, v in amp.items()}, strength * other, rng), W.exchange(S, rng)
    size = W.spread(ex)
    Y = T.yardstick([W.planted(t, e[0], sum(beta[t.organ]), genes, [(e[1], t.info["raw"][1])], size) for t, e in zip(S, ex)], genes, seed)
    common, own = T.true_parts(beta, organs, "skin", Y)
    drawn = [P.true_state(c, h, rng) for (_, h), c in zip(Z["four"], Z["four_c"])]
    for case, kept in AFTER.items():
        E = [(s, M.terms(h, planted(h, c, x, M.masks(h.case, h.stratum).astype(bool), kept, common, own, size, genes), Y, *M.draws(h, n, [seed, i]))) for i, ((s, h), c, x) in enumerate(zip(Z["four"], Z["four_c"], drawn))]
        for name, inside in SETS.items():
            out.append(dict(seed=seed, strength=strength, test="after", set=name, case=case, **M.rise([e for s, e in E if inside(s)], n)))
    drawn = [P.true_state(c, h, rng) for (_, h), c in zip(Z["first"], Z["first_c"])]
    for case, kept in BEFORE.items():
        E = [(s, D.terms(h, planted(h, c, x, (h.case, ~h.case), kept, common, own, size, genes), Y, *D.draws(h, n, [seed, i]))) for i, ((s, h), c, x) in enumerate(zip(Z["first"], Z["first_c"], drawn))]
        for name, inside in (("new series", lambda s: True), ("PSORT", SETS["PSORT"])):
            out.append(dict(seed=seed, strength=strength, test="before", set=name, case=case, **M.ratio([e for s, e in E if inside(s)], n)))
    D.log("run", seed, strength, "done")
    return out


def table(R):
    """Per strength, set and case: mean, spread, stated error, coverage and calls at one-sided 5 %. Gate at the strength whose errors are those of A615."""
    rows, held = [], lambda v, k, t: float(((v[f"{k}_lo"] <= t) & (v[f"{k}_hi"] >= t)).mean())
    for (strength, name, case), v in R[R.test == "after"].groupby(["strength", "set", "case"], sort=False):
        k = AFTER[case]
        for what, truth in (("rise", k[0] - k[1]), ("rise_over_inflamed", k[0] - k[1] - k[2] + k[3])):
            q = f"own_{what}"
            rows.append(dict(strength=strength, set=name, case=case, what=what, truth=truth, mean=v[q].mean(), sd=v[q].std(), stated_se=v[f"{q}_se"].mean(), coverage=held(v, q, truth), called=(v[f"{q}_p"] < .05).mean(), called_strict=(v[f"{q}_p"] < .01).mean(), runs=len(v)))
    for (strength, name, case), v in R[R.test == "before"].groupby(["strength", "set", "case"], sort=False):
        a, b = BEFORE[case]
        rows.append(dict(strength=strength, set=name, case=case, what="plaque / uninvolved", truth=a / b, mean=np.exp(np.log(v.own).mean()), sd=np.log(v.own).std(), stated_se=v.own_se.mean(), coverage=held(v, "own", a / b) if a else np.nan, called=(v.own_p < .05).mean(), called_strict=(v.own_p < .01).mean(),
                         runs=len(v), se_plaque=v.case_own_se.mean(), se_uninvolved=v.control_own_se.mean(), own_plaque=v.case_own.mean(), own_uninvolved=v.control_own.mean()))
    return pd.DataFrame(rows)


def gate(t, strength, runs):
    """Power >= .8 for the stated effect, calls without an effect as many as a valid test gives, mean within .1 of the truth."""
    q = t[t.strength == strength].set_index(["set", "what", "case"])
    few = lambda s, w, c: T.few(np.r_[np.ones(round(q.called[s, w, c] * runs)), np.zeros(runs - round(q.called[s, w, c] * runs))].astype(bool))      # noqa: E731
    out = {"H617.1": bool(q.called["new series", "plaque / uninvolved", "all lost"] >= .8 and few("new series", "plaque / uninvolved", "nothing lost"))}
    for h, what, null in (("H617.2", "rise", "no return"), ("H617.3", "rise_over_inflamed", "second visit")):
        for s in SETS:
            ok = bool(q.called[s, what, "full return"] >= .8 and few(s, what, null) and few(s, what, "no return") and abs(q["mean"][s, what, "full return"] - 1) <= .1)
            out[h if s == "all trials" else f"{h}, PSORT alone"] = ok
            out[f"{h}, {s}: half a return found"] = float(q.called[s, what, "half return"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--strength", type=float, nargs="+", default=[1, .4])
    ap.add_argument("--table", action="store_true")
    a = ap.parse_args()
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 100)
    if not a.table:
        M.limit_threads(8)
        Z.update(M.prepare(), amp=W.amplitudes())
        Z["first"] = Z["two"][M.FIRST]
        for k in ("four", "first"):
            c = [(s, h, D.read_clock(h, C.CLOCK, Z["offset"])) for s, h in Z[k]]
            ok = [M.readable(v, h) for _, h, v in c]
            D.log(k, sum(ok), "of", len(ok), "series can be read:", {s.name: round(v.reliability, 2) for s, _, v in c})
            Z[k], Z[f"{k}_c"] = [(s, h) for (s, h, _), o in zip(c, ok) if o], [v for (_, _, v), o in zip(c, ok) if o]
        for _, h in Z["four"] + Z["first"]:
            h.context = None
        for c in Z["four_c"] + Z["first_c"]:
            c.y = None
        Q = []
        with mp.get_context("fork").Pool(a.jobs, maxtasksperchild=4) as pool:
            for x in pool.imap_unordered(run, [(i, v) for i in range(a.first, a.first + a.runs) for v in a.strength]):      # saved after every run
                Q += x
                pd.DataFrame(Q).to_csv(OUT / "power_runs.csv", index=False)
    R = pd.read_csv(OUT / "power_runs.csv")
    t = table(R)
    t.to_csv(OUT / "power.csv", index=False)
    print(t.round(3).to_string(index=False))
    g = {str(v): gate(t, v, int(t[t.strength == v].runs.min())) for v in sorted(R.strength.unique())}
    json.dump(g, open(OUT / "gate.json", "w"), indent=1)
    print(json.dumps(g, indent=1), flush=True)


if __name__ == "__main__":
    main()
