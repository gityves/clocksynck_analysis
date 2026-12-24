"""A590, descriptive: two glands per person (Sjogren's against control). The compass does not compare groups with fewer than three
anchors, so the agreement of the two clocks is read as the complex correlation of their states over the persons of each group.

    python sjogren_pair.py      # ../output/sjogren_pair.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a590 as A  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from clocksync import pairwise  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402

N, SETS = 4000, 200


def r_of(a, b, w=None):
    """Complex correlation along the last axis (samples); w: weights (draws x samples)."""
    w = np.ones((1, a.shape[-1])) if w is None else w
    m = lambda v: w @ v.T / w.sum(1)[:, None]                                         # noqa: E731
    c = m(a * np.conj(b)) - m(a) * np.conj(m(b))
    return c / np.sqrt((m(np.abs(a) ** 2) - np.abs(m(a)) ** 2) * (m(np.abs(b) ** 2) - np.abs(m(b)) ** 2))


def main():
    warnings.filterwarnings("ignore")
    t, d, *_ = A.load("sjogren")
    rng = np.random.default_rng(590)
    sets = [None, *pairwise.companions(t, SETS, "matched", rng), *pairwise.companions(t, SETS, "responsive", rng)]
    a, b = sorted(t.compartment.unique())
    row = {k: pd.Series(np.flatnonzero(t.compartment == k), index=t.donor[t.compartment == k]) for k in (a, b)}
    who = np.intersect1d(row[a].index, row[b].index)
    pos = {k: v[who].to_numpy() for k, v in row.items()}
    Z = np.array([pairwise.states(t, w) for w in sets])
    za, zb, case = Z[:, pos[a]], Z[:, pos[b]], (d.arm.reindex(who) == "case").to_numpy()
    rows, est = [], {}
    for g, k in (("Sjogren's", case), ("control", ~case)):
        e = r_of(za[:, k], zb[:, k])[0]
        n = int(k.sum())
        boot = np.abs(r_of(za[:1][:, k], zb[:1][:, k], rng.multinomial(n, np.ones(n) / n, size=N).astype(float))[:, 0])
        est[g] = e
        rows.append(dict(group=g, persons=n, agreement=abs(e[0]), lo=np.quantile(boot, .025), hi=np.quantile(boot, .975), offset_h=np.angle(e[0]) * HOURS,
                         matched_q95=np.quantile(np.abs(e[1:SETS + 1]), .95), responsive_q95=np.quantile(np.abs(e[SETS + 1:]), .95)))
    diff = np.arctanh(np.abs(est["Sjogren's"])) - np.arctanh(np.abs(est["control"]))
    null = []
    for _ in range(N):
        k = rng.permutation(case)
        null.append(np.arctanh(np.abs(r_of(za[:1][:, k], zb[:1][:, k])[0, 0])) - np.arctanh(np.abs(r_of(za[:1][:, ~k], zb[:1][:, ~k])[0, 0])))
    R = pd.DataFrame(rows).assign(p_difference=(1 + np.sum(np.abs(null) >= abs(diff[0]))) / (1 + N), companions_below=float(np.mean(diff[1:] < diff[0])), glands=f"{a} / {b}")
    R.to_csv(A.OUT / "sjogren_pair.csv", index=False)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
