"""A559 scoring run (registered in paper/docs/registered_experiments.md, "A559"): tumour T-cell activation and abundance
against the clock state of the same patient's normal lung, TCGA + CPTAC LUAD.

States, gene sets and statistic are those of `power_a559.py`. H559.1 activation, any-peak (primary); H559.2 activation,
directed at 17 h, and H559.3 abundance, any-peak (Holm over the two).

    python score_a559.py             -> output/score/{tests,descriptive,excluded}.csv
    python score_a559.py --scramble  -> output/scramble/ (tumours permuted between patients: code check only)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

import power_a559 as P
from clocksync import stats as S
from clocksync.config import limit_threads

N_PERM, N_BOOT, N_SIM = 10_000, 2_000, 4_000
ROT = np.exp(1j * P.PEAK / S.HOURS)
READ = {"any-peak": np.abs, "directed": lambda c: np.real(c * ROT)}


def score(log_cpm, genes, adjust=True):
    """Mean log2 CPM of the genes, less its least-squares fit on T-cell abundance (within one cohort)."""
    y = log_cpm[genes].mean(axis=1).to_numpy()
    if adjust:
        A = np.c_[np.ones(len(y)), log_cpm[P.ABU].mean(axis=1)]
        y = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    return y - y.mean()


def pooled(cohorts, ys, states):
    """Patient-weighted sum over cohorts of the complex statistic; `states(c)` is n or sets x n."""
    N = sum(c["n"] for c in cohorts)
    return sum(c["n"] / N * P.stat(y, states(c))[0] for c, y in zip(cohorts, ys))


def test(cohorts, ys, orders):
    """One row per reading (any-peak, directed): statistic, permutation p, 95th percentiles of the gene sets."""
    obs = pooled(cohorts, ys, lambda c: c["z"])[0]
    null = pooled(cohorts, ys, lambda c: c["z"][orders[c["name"]]])
    comp = {k: pooled(cohorts, ys, lambda c: c["comp"][k]) for k in ("matched", "responsive")}
    rows = {}
    for name, f in READ.items():
        o = float(f(obs))
        rows[name] = dict(patients=sum(c["n"] for c in cohorts), statistic=o, null_mean=float(f(null).mean()), null_sd=float(f(null).std()),
                          p=float((1 + (f(null) >= o).sum()) / (1 + N_PERM)), peak_h=float(-np.angle(obs) * S.HOURS % 24),
                          **{f"{k}_q95": float(np.quantile(f(v), .95)) for k, v in comp.items()},
                          **{f"{k}_percentile": float(100 * (f(v) < o).mean()) for k, v in comp.items()})
        rows[name]["above_sets"] = o > max(rows[name]["matched_q95"], rows[name]["responsive_q95"])
    return rows


def peak_interval(cohorts, ys, rng):
    """90 % interval of the implied peak: patients resampled within cohort, circular deviations from the estimate."""
    centre = np.angle(pooled(cohorts, ys, lambda c: c["z"])[0])
    N, tot = sum(c["n"] for c in cohorts), 0
    for c, y in zip(cohorts, ys):
        i = rng.integers(0, c["n"], (N_BOOT, c["n"]))
        Y, Z = y[i], c["z"][i]
        Y, Z = Y - Y.mean(1, keepdims=True), Z - Z.mean(1, keepdims=True)
        tot = tot + c["n"] / N * (Y * Z.conj()).sum(1) / np.sqrt((Y ** 2).sum(1) * (np.abs(Z) ** 2).sum(1))
    dev = -np.angle(tot * np.exp(-1j * centre)) * S.HOURS
    lo, hi = np.quantile(dev, [.05, .95])
    est = -centre * S.HOURS
    return dict(peak_lo90=float((est + lo) % 24), peak_hi90=float((est + hi) % 24), peak_width90_h=float(hi - lo))


def excluded(cohorts, observed, name, k_seed):
    """Share of simulated |c| at or below the observed one, per effect size and true peak; excluded if < 5 % at every peak."""
    phase_loss, rows = np.exp(-(P.PHASE_ERROR_H / S.HOURS) ** 2 / 2), []
    N = sum(c["n"] for c in cohorts)
    for unit, sizes in (("R", (0.15, 0.23, 0.30, 0.45)), ("fold", P.FOLDS)):
        for i, size in enumerate(sizes):
            low = {}
            for peak in range(0, 24, 3):
                rng = np.random.default_rng([P.SEED, 50, k_seed, int(unit == "fold"), i, peak])
                tot = 0
                for c in cohorts:
                    e = rng.normal(size=(N_SIM, c["n"]))
                    if unit == "R":
                        Y = size * P.axis(c["z"], peak) + np.sqrt(1 - size ** 2) * e
                    else:
                        wave = np.log2(size) / 2 * phase_loss * np.cos(np.angle(c["z"]) - peak / S.HOURS)
                        Y = wave + np.sqrt(max(c["info"][f"sd_{name}"] ** 2 - wave.var(), 1e-6)) * e
                    tot = tot + c["n"] / N * P.stat(Y, c["z"])[:, 0]
                low[f"share_{peak}h"] = float((np.abs(tot) <= observed).mean())
            rows.append(dict(score=name, unit=unit, size=size, max_share=max(low.values()), excluded=max(low.values()) < .05, **low))
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scramble", action="store_true"); a = ap.parse_args()
    limit_threads(4)
    out = P.OUT / ("scramble" if a.scramble else "score"); out.mkdir(parents=True, exist_ok=True)
    C = [P.cohort(n, i) for i, n in enumerate(("TCGA", "CPTAC"))]
    if a.scramble:
        rng = np.random.default_rng(1)
        for c in C:
            c["log_cpm"] = c["log_cpm"].iloc[rng.permutation(c["n"])]
    rng = np.random.default_rng([P.SEED, 40])
    orders = {c["name"]: np.argsort(rng.random((N_PERM, c["n"])), axis=1) for c in C}
    ys = {"activation": [score(c["log_cpm"], P.ACT) for c in C], "abundance": [score(c["log_cpm"], P.ABU, False) for c in C]}
    for name, y in ys.items():  # the scores are those of the power note
        assert np.allclose([v.std() for v in y], [c["info"][f"sd_{name}"] for c in C], rtol=.02)

    res = {k: test(C, y, orders) for k, y in ys.items()}
    T = pd.DataFrame([dict(hypothesis=h, score=s, reading=r, **res[s][r]) for h, s, r in (
        ("H559.1", "activation", "any-peak"), ("H559.2", "activation", "directed"), ("H559.3", "abundance", "any-peak"))])
    p2, p3 = T.p[1], T.p[2]
    lo, hi = min(p2, p3), max(p2, p3)
    holm = {lo: min(1, 2 * lo), hi: min(1, max(2 * lo, hi))}
    T["p_adjusted"] = [T.p[0], holm[p2], holm[p3]]
    T["passed"] = (T.p_adjusted < .05) & T.above_sets
    for i, s in enumerate(ys):
        for k, v in peak_interval(C, ys[s], np.random.default_rng([P.SEED, 41, i])).items():
            T.loc[T.score == s, k] = v
    T.to_csv(out / "tests.csv", index=False)

    rows = []
    def add(label, cohorts, y):  # noqa: E306
        for r, v in test(cohorts, y, orders).items():
            if r == "directed" and label.startswith("abundance"):
                continue  # abundance is not read at 17 h (registered)
            rows.append(dict(analysis=label, reading=r, **v))
    for i, c in enumerate(C):
        for s in ys:
            add(f"{s}, {c['name']} alone", [c], [ys[s][i]])
    add("activation, not adjusted for abundance", C, [score(c["log_cpm"], P.ACT, False) for c in C])
    for g in P.ACT:
        add(f"activation without {g}", C, [score(c["log_cpm"], [x for x in P.ACT if x != g]) for c in C])
    D = pd.DataFrame(rows); D.to_csv(out / "descriptive.csv", index=False)
    E = pd.DataFrame([r for i, s in enumerate(ys) for r in excluded(C, res[s]["any-peak"]["statistic"], s, i)])
    E.to_csv(out / "excluded.csv", index=False)
    pd.set_option("display.width", 300, "display.max_columns", 40)
    for t in (T, D, E):
        print(t.round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
