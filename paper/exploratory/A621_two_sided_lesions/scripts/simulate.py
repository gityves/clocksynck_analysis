"""A621: how often the two-directional lesion test calls a clock 'quieter', on the real pairs of the three lesions.

quiet tissue: labels swapped at random within persons, the clock of the case scaled.
real lesion : labels kept, each expression-matched set in turn plays the clock (left out of its family), scaled the same way.
The rule is the package's: two-sided swap p of r, and twice the tail of t below 0.05 for both families. The swap null of the
pretend clock and of every set uses the same swaps, drawn once per lesion, which makes 200 pretend clocks affordable.

    python simulate.py        -> output/simulation.csv, output/h621.csv
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a621 import LESIONS, OUT, inputs  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import _centred, cohort_states, log_expr, pseudo_waveforms  # noqa: E402
from clocksync.waveform import gtex  # noqa: E402

SCALES, N_NULL, N_SETS, N_DRAWS = (1.0, 0.8, 0.7, 0.6, 0.5), 1000, 200, 200


def ratios(states, flips):
    """r of one gene set under every row of `flips` (True: the person's two samples exchanged)."""
    case, case_noise, reference, reference_noise = _centred(states)
    n, flips = len(case), flips.astype(float)

    def variance(first, second, noise_first, noise_second):
        total = first.sum(0) + flips @ (second - first)
        squares = (first**2).sum() + flips @ ((second**2).sum(1) - (first**2).sum(1))
        noise = noise_first.mean() + flips @ (noise_second - noise_first) / n
        return (squares - (total**2).sum(1) / n) / (n - 1) - noise

    a, b = variance(case, reference, case_noise, reference_noise), variance(reference, case, reference_noise, case_noise)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((a > 0) & (b > 0), np.log(a) - np.log(b), np.nan)


def scaled(states, a):
    """The case's deviations and their counting noise scaled by `a`: r changes by exactly 2 ln a."""
    case, noise, reference, reference_noise = states
    middle = case.mean(0)
    return middle + a * (case - middle), a**2 * noise, reference, reference_noise


def exchange(states, flip):
    """A tissue pair without a lesion: centred samples of the persons in `flip` exchanged."""
    case, noise, reference, reference_noise = _centred(states)
    return (np.where(flip[:, None], reference, case), np.where(flip, reference_noise, noise),
            np.where(flip[:, None], case, reference), np.where(flip, noise, reference_noise))


def tail(clock, sets):
    """Twice the tail of t on the side of r. Column 0: observed; the others: the swaps."""
    t = (clock - np.nanmedian(sets, 0)) / np.nanstd(sets, 0, ddof=1)
    null = t[1:][np.isfinite(t[1:])]
    beyond = null >= t[0] - 1e-12 if clock[0] > 0 else null <= t[0] + 1e-12
    return 2 * (1 + beyond.sum()) / (1 + len(null))


def called(clock, families):
    r, null = clock[0], clock[1:][np.isfinite(clock[1:])]
    if not np.isfinite(r) or (1 + np.sum(np.abs(null) >= abs(r))) / (1 + len(null)) >= 0.05:
        return 0
    return int(np.sign(r)) if all(tail(clock, s) < 0.05 for s in families) else 0


def lesion(series):
    limit_threads(1)
    data, kw = inputs(series)
    counts, sheet = kw["values"] == "counts", kw["samples"]
    data = data.assign(depth=data.sum(1)) if counts else data
    part = {k: data[(sheet.compartment == k).to_numpy()].set_axis(sheet.donor[sheet.compartment == k]).sort_index()
            for k in ("lesion", "nonlesion")}
    case, reference = part["lesion"], part["nonlesion"].loc[part["lesion"].index]
    genes = [g for g in reference if g != "depth"]
    waveform = gtex()
    waveform = waveform.drop([g for g in waveform.genes if g not in genes] or ["none"])
    x = reference[genes]
    means = (log_expr(x, reference.depth) if counts else x).mean().dropna()
    states = {kind: [cohort_states(case, reference, counts, w) for w in pseudo_waveforms(
        means, N_SETS, np.random.default_rng([621, i]), waveform, kind)] for i, kind in enumerate(("matched", "responsive"))}
    clock = cohort_states(case, reference, counts, waveform)
    rng = np.random.default_rng([621, 9])
    swaps = np.vstack([np.zeros(len(case), bool), rng.random((N_NULL, len(case))) < 0.5])
    rows = []

    real = {k: np.array([ratios(s, swaps) for s in v]) for k, v in states.items()}
    for a in SCALES:
        for j, s in enumerate(states["matched"]):
            mine = ratios(scaled(s, a), swaps)
            rows.append(dict(setting="real lesion", scale=a, call=called(mine, (np.delete(real["matched"], j, 0),
                                                                                 real["responsive"]))))
    for _ in range(N_DRAWS):
        flip = rng.random(len(case)) < 0.5
        families = [np.array([ratios(exchange(s, flip), swaps) for s in v]) for v in states.values()]
        for a in SCALES:
            rows.append(dict(setting="quiet tissue", scale=a, call=called(ratios(scaled(exchange(clock, flip), a), swaps), families)))
    print(series, "done", flush=True)
    return pd.DataFrame(rows).assign(series=series, lesion=LESIONS[series], pairs=len(case))


def main():
    with ProcessPoolExecutor(3) as pool:
        t = pd.concat(pool.map(lesion, LESIONS), ignore_index=True)
    s = t.groupby(["series", "lesion", "pairs", "setting", "scale"]).call.agg(
        draws="size", quieter=lambda c: (c < 0).sum(), louder=lambda c: (c > 0).sum()).reset_index()
    s["any"] = s.quieter + s.louder
    s["share_quieter"] = s.quieter / s.draws
    s["any_lower_95"] = [beta.ppf(0.025, k, n - k + 1) if k else 0.0 for k, n in zip(s["any"], s.draws)]
    s.to_csv(OUT / "simulation.csv", index=False)
    rows = []
    for series, g in s.groupby("series"):
        null, loss = g[g.scale == 1.0], g[(g.scale == 0.8) & (g.setting == "real lesion")].iloc[0]
        rows.append(dict(series=series, lesion=LESIONS[series], H621_1=bool((null.any_lower_95 <= 0.05).all()),
                         largest_false_rate=float((null["any"] / null.draws).max()), power_20pct_loss=loss.share_quieter,
                         H621_2=bool(loss.share_quieter >= 0.8)))
    pd.DataFrame(rows).to_csv(OUT / "h621.csv", index=False)
    print(s.to_string(), pd.DataFrame(rows).to_string(), sep="\n\n")


if __name__ == "__main__":
    main()
