"""A613, power before scoring. Real expression, states exchanged between donors, planted programmes (half the size of A100, as power612.py):
"unrelated": random genes only; "clock factor": the same and the 300 genes that BMAL1 binds best, at one hour; "cue": the same with one of the nine cue
factors. Is the planted factor called, and is another one called in its place?

    python power613.py [--jobs 6] [--runs 36]       # ../output/{power,power_runs}.csv
"""
import argparse
import multiprocessing as mp
import warnings

import a613 as F
import numpy as np
import pandas as pd
import power612 as W
from statsmodels.stats.multitest import multipletests

import atlas as T

Z = {}


def bound(factor, amp, other, organs, rng, n=300):
    """organ -> 2 x genes: the genes that a factor binds best, all at one hour."""
    b = np.zeros((2, len(Z["genes"])))
    i, a = np.argsort(-Z["B"][factor].to_numpy())[:n], rng.uniform(0, 2 * np.pi)
    b[:, i] = np.exp(rng.normal(0, .35, n)) * np.array([[np.cos(a)], [np.sin(a)]])
    return {o: amp.get(o, other) * b for o in organs}


def run(seed):
    F.limit_threads(2)
    warnings.filterwarnings("ignore")
    rng, out = np.random.default_rng([6130, seed]), []
    S, genes, organs, X, names = Z["sudden"], Z["genes"], Z["organs"], Z["B"].to_numpy(float), np.array(Z["B"].columns)
    ex = W.exchange(S, rng)
    size, beta = W.spread(ex), W.plant(S, organs, genes, *Z["amp"], rng)
    cues, clock = np.isin(names, F.CUES), np.isin(names, F.CLOCK)
    for case, f in (("unrelated", None), ("clock factor", "ARNTL"), ("cue", F.CUES[seed % len(F.CUES)])):
        more = bound(f, *Z["amp"], organs, rng) if f else dict.fromkeys(organs, 0)
        con = T.contexts_of([W.planted(t, e[0], sum(beta[t.organ]) + more[t.organ], genes, [(e[1], t.info["raw"][1])], size) for t, e in zip(S, ex)], genes)
        D = F.activities(F.Slopes(con, organs, genes), X, F.gene_weights(con, genes), 400, rng)
        p, z2 = D["p"][0], D["z2"][0]
        sets = np.array([z2[rng.choice(len(names), clock.sum(), replace=False)].mean() for _ in range(2000)])
        holm = dict(zip(names[cues], multipletests(p[cues], method="holm")[1]))
        out.append(dict(seed=seed, case=case, planted=f, control_p=(1 + np.sum(sets >= z2[clock].mean())) / 2001, called=";".join(k for k, v in holm.items() if v < .05), found=bool(f in holm and holm[f] < .05),
                        others=sum(v < .05 for k, v in holm.items() if k != f), best=names[np.argmax(z2)], share_p05=(p < .05).mean(), share_p05_donors_only=(D["p_donors"][0] < .05).mean(), unexplained=D["more"][0]))
    T.log("run", seed, "done")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=36)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    F.limit_threads(4)
    Z.update(T.load(groups=(), elsewhere=False))
    B = F.F.binding("hg38")
    Z["genes"] = [g for g in Z["genes"] if g in B.index]
    Z["B"], Z["amp"] = B.loc[Z["genes"]], W.amplitudes()
    R = []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for x in pool.imap_unordered(run, range(a.runs)):
            R += x
            pd.DataFrame(R).to_csv(F.OUT / "power_runs.csv", index=False)
    R = pd.DataFrame(R)
    t = R.groupby("case").agg(runs=("seed", "size"), control_passes=("control_p", lambda v: (v < .05).mean()), found=("found", "mean"), another_cue_called=("others", lambda v: (v > 0).mean()), factors_p05=("share_p05", "mean"), factors_p05_donors_only=("share_p05_donors_only", "mean"))
    t.to_csv(F.OUT / "power.csv")
    pd.set_option("display.width", 220)
    print(t.round(3).to_string())
    print(R[R.case == "cue"].groupby("planted").agg(found=("found", "mean"), others=("others", "mean"), called=("called", lambda v: " | ".join(sorted(set(v))))).round(2).to_string())


if __name__ == "__main__":
    main()
