"""A617, POST HOC (written after scoring, 2026-12-25): the comparisons of block 1 strictly within trials.

The registered joint fit gives every arm of a trial its own weight, so a difference between trials can enter a comparison of arms. Here every trial gives
its own difference between arms, and trials are averaged with one weight each: half the harmonic mean of what its arms tell about that part (a fixed effect
per trial). The registered calls stand; this only shows how much of them hangs on the pooling.

    python within617.py check [--jobs 6] [--runs 120]   # planted programmes, both poolings: ../output/within_check.csv (no real link read)
    python within617.py score                           # ../output/within.csv, within_series.csv"""
import argparse
import multiprocessing as mp
import warnings

import a617 as M
import numpy as np
import pandas as pd
import power612 as W
import power615 as P
import power617 as F

D, T, C, OUT, PARTS = M.D, M.T, M.C, M.OUT, M.PARTS
CONTRAST = {"rise": (1, -1), "rise_over_inflamed": (1, -1, -1, 1), "plaque_minus_uninvolved": (1, -1)}      # arms in the order of a617.ARMS; plaque, uninvolved


def differences(e, signs):
    """One trial: draws x (common, own) difference between its arms, and its weight per part."""
    N_, b, _ = e
    a = len(signs)
    x = np.linalg.solve(N_.sum(0) + 1e-9 * np.trace(N_.sum(0), axis1=1, axis2=2)[:, None, None] * np.eye(N_.shape[-1]), b.sum(0)[..., None])[..., 0].reshape(N_.shape[1], -1, 4)[..., [0, 2]]
    tells = np.stack([np.stack([N_[i][:, 4 * i + j, 4 * i + j] for j in (0, 2)], -1) for i in range(a)])
    return np.einsum("dap,a->dp", x[:, :a], np.array(signs, float)), 1 / np.sum(1 / np.maximum(tells, 1e-9), 0)


def within(E, signs):
    """Differences averaged over the trials that have all the arms: draws x (common, own)."""
    q = [differences(e, signs) for e in E if e[2][:len(signs), 0].min() > 0]
    w = np.stack([w for _, w in q])
    return (w * np.stack([d for d, _ in q])).sum(0) / w.sum(0), len(q)


def summary(E, what, n):
    """Difference, interval (patients resampled), one-sided p of the registered direction. The null draws: 0 visits or tissues exchanged, 1 outcomes exchanged."""
    x, trials = within(E, CONTRAST[what])
    x, z = M.split(x, n, int(what == "rise_over_inflamed"))
    lo, hi = M.L.interval(x)
    out = dict(trials=trials)
    for j, p in enumerate(PARTS):
        out |= {p: x[0, j], f"{p}_lo": lo[j], f"{p}_hi": hi[j], f"{p}_se": x[1:, j].std(), f"{p}_p": (1 + np.sum(z[:, j] <= x[0, j] if what == "plaque_minus_uninvolved" else z[:, j] >= x[0, j])) / (n + 1)}
    return out


def joint(E, what, n):
    """The registered pooling, same summary."""
    if what == "plaque_minus_uninvolved":
        k = M.solve(E, ((0, 1),))
        d = k[:, 0] - k[:, 1]
        x, z = M.split(d, n, 0)
        side = np.less_equal
    else:
        d = M.change(E)[0 if what == "rise" else 1]
        x, z = M.split(d, n, int(what == "rise_over_inflamed"))
        side = np.greater_equal
    lo, hi = M.L.interval(x)
    return {k: v for j, p in enumerate(PARTS) for k, v in {p: x[0, j], f"{p}_lo": lo[j], f"{p}_hi": hi[j], f"{p}_se": x[1:, j].std(), f"{p}_p": (1 + np.sum(side(z[:, j], x[0, j]))) / (n + 1)}.items()}


# ---- planted programmes ------------------------------------------------------------------------------------------------------------------------

CASES = {"after": {"nothing returns": (0, 0, 0, 0), "both rise alike": (.5, 0, .5, 0), "return in cleared only": (1, 0, 0, 0), "half a return": (.5, 0, 0, 0)},
         "before": {"nothing lost": (1, 1), "all lost": (0, 1), "half lost": (.5, 1)}}
Z = F.Z


def run(job, n=200):
    """One planted world, read with both poolings; `shift`: spread of a trial's own programme, the same in all its arms."""
    seed, strength, shift = job
    M.limit_threads(2)
    warnings.filterwarnings("ignore")
    rng, out = np.random.default_rng([6171, seed, int(100 * strength), int(100 * shift)]), []
    S, genes, organs, (amp, other) = Z["sudden"], Z["genes"], Z["organs"], Z["amp"]
    beta, ex = W.plant(S, organs, genes, {k: strength * v for k, v in amp.items()}, strength * other, rng), W.exchange(S, rng)
    size = W.spread(ex)
    Y = T.yardstick([W.planted(t, e[0], sum(beta[t.organ]), genes, [(e[1], t.info["raw"][1])], size) for t, e in zip(S, ex)], genes, seed)
    common, own = T.true_parts(beta, organs, "skin", Y)
    for when, where, tests in (("after", "four", ("rise", "rise_over_inflamed")), ("before", "first", ("plaque_minus_uninvolved",))):
        drawn, off = [P.true_state(c, h, rng) for (_, h), c in zip(Z[where], Z[f"{where}_c"])], rng.normal(0, shift, len(Z[where])) if shift else np.zeros(len(Z[where]))
        for case, kept in CASES[when].items():
            E = []
            for i, ((s, h), c, x) in enumerate(zip(Z[where], Z[f"{where}_c"], drawn)):
                arms = M.masks(h.case, h.stratum).astype(bool) if when == "after" else (h.case, ~h.case)
                draws = M.draws(h, n, [seed, i]) if when == "after" else D.draws(h, n, [seed, i])
                E.append(M.terms(h, F.planted(h, c, x, arms, [k + off[i] for k in kept], common, own, size, genes), Y, *draws))
            for what in tests:
                truth = float(np.dot(kept, CONTRAST[what])) if len(CONTRAST[what]) == len(kept) else kept[0] - kept[1]
                for name, r in (("registered", joint(E, what, n)), ("within trials", summary(E, what, n))):
                    out.append(dict(seed=seed, strength=strength, shift=shift, what=what, case=case, truth=truth, pooling=name, **{k: r[k] for k in ("own", "own_lo", "own_hi", "own_se", "own_p")}))
    D.log("run", seed, shift, "done")
    return out


def check(jobs, runs, strength, shifts):
    Z.update(M.prepare(), amp=W.amplitudes())
    Z["first"] = Z["two"][M.FIRST]
    for k in ("four", "first"):
        c = [(s, h, D.read_clock(h, C.CLOCK, Z["offset"])) for s, h in Z[k]]
        ok = [M.readable(v, h) for _, h, v in c]
        Z[k], Z[f"{k}_c"] = [(s, h) for (s, h, _), o in zip(c, ok) if o], [v for (_, _, v), o in zip(c, ok) if o]
    for _, h in Z["four"] + Z["first"]:
        h.context = None
    for c in Z["four_c"] + Z["first_c"]:
        c.y = None
    Q = []
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=4) as pool:
        for x in pool.imap_unordered(run, [(i, strength, v) for i in range(runs) for v in shifts]):
            Q += x
            pd.DataFrame(Q).to_csv(OUT / "within_check_runs.csv", index=False)
    R = pd.DataFrame(Q)
    g = R.groupby(["shift", "what", "case", "pooling"], sort=False)
    t = g.agg(truth=("truth", "first"), mean=("own", "mean"), sd=("own", "std"), stated_se=("own_se", "mean"), runs=("own", "size")).assign(called=g.own_p.apply(lambda v: (v < .05).mean()), coverage=g.apply(lambda v: ((v.own_lo <= v.truth) & (v.own_hi >= v.truth)).mean())).reset_index()
    t.to_csv(OUT / "within_check.csv", index=False)
    pd.set_option("display.width", 230, "display.max_rows", 100)
    print(t.round(3).to_string(index=False), flush=True)


# ---- the trials ----------------------------------------------------------------------------------------------------------------------------------


def score(n):
    _Z = M.prepare()
    Y = T.yardstick(_Z["sudden"], _Z["genes"])
    four, first = [], []
    for k, to in (("four", four), ("first", first)):
        for i, (s, h) in enumerate(_Z["four"] if k == "four" else _Z["two"][M.FIRST]):
            c = D.read_clock(h, C.CLOCK, _Z["offset"])
            if M.readable(c, h):
                to.append((s, M.terms(h, c, Y, *(M.draws(h, n, [0, 0, i]) if k == "four" else D.draws(h, n, [M.SEED, 0, 1, i])))))
    rows, per = [], []
    for what, E in (("plaque_minus_uninvolved", first), ("rise", four), ("rise_over_inflamed", four)):
        for name, inside in F.SETS.items():
            e = [x for s, x in E if inside(s)]
            rows += [dict(what=what, set=name, pooling="registered", **joint(e, what, n)), dict(what=what, set=name, pooling="within trials", **summary(e, what, n))]
        w = {s.name: differences(x, CONTRAST[what])[1][0, 1] for s, x in E if x[2][:len(CONTRAST[what]), 0].min() > 0}
        for s, x in E:
            if s.name in w:
                r = summary([x], what, n)
                per.append(dict(what=what, series=s.name, weight=w[s.name] / sum(w.values()), **{k: r[k] for k in ("own", "own_lo", "own_hi", "own_se", "common", "common_se")}))
    t, p = pd.DataFrame(rows), pd.DataFrame(per)
    t.to_csv(OUT / "within.csv", index=False), p.to_csv(OUT / "within_series.csv", index=False)
    pd.set_option("display.width", 230, "display.max_columns", 30)
    print(t.round(3).to_string(index=False), "\n", p.round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("check", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=120)
    ap.add_argument("--strength", type=float, default=.55)
    ap.add_argument("--shift", type=float, nargs="+", default=[0, .4])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    M.limit_threads(8)
    check(a.jobs, a.runs, a.strength, a.shift) if a.stage == "check" else score(M.N)
