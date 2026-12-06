"""Audit, author's concern 4: how optimistic is the per-compartment detection limit of the exploratory tier?

compass `_classify` reports mde = (z_{1 - alpha/2} + z_0.8) x null SD with alpha = 0.05 unadjusted for every
exploratory compartment-axis pair, but a call needs a Benjamini-Hochberg-adjusted p < 0.05 over all m = 4 x K pairs
(compartments x axes). Here: the effect (in null-SD units) detected with 80 % power once BH is applied, when m1 of the
m pairs carry that same effect and the others none (asymptotic BH threshold: the fixed point t = alpha G(t), G the
share of p values below t), against compass's 2.80. The ratio is the factor by which compass's exploratory limit is
too small; it is 1 wherever a gene-set 95th percentile of |z| above the BH threshold sets the bar instead.

    python check_mde_tiers.py   ->  output/mde_tiers.csv
"""

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm

from common import OUT
from clocksync.config import limit_threads

limit_threads(1)

ALPHA, POWER = 0.05, 0.80


def power(mu, t):
    """Two-sided test at level t, effect mu (SD units)."""
    c = norm.isf(t / 2)
    return norm.sf(c - mu) + norm.cdf(-c - mu)


def bh_threshold(mu, m, m1):
    """Asymptotic BH p-value threshold with m1 effects mu among m tests."""
    g = lambda t: ((m - m1) * t + m1 * power(mu, t)) / m
    f = lambda t: t - ALPHA * g(t)
    ts = np.logspace(np.log10(ALPHA), np.log10(ALPHA / m * 1e-6), 600)  # from alpha down: BH takes the largest root
    fs = np.array([f(t) for t in ts])
    j = np.flatnonzero(fs <= 0)
    if not len(j):
        return 0.0  # no fixed point above 0: BH rejects nothing
    j = j[0]
    return ALPHA if j == 0 else brentq(f, ts[j], ts[j - 1])


def mde_bh(m, m1):
    return brentq(lambda mu: (power(mu, t) if (t := bh_threshold(mu, m, m1)) > 0 else 0.0) - POWER, 0.5, 10.0)


def main():
    compass = norm.isf(ALPHA / 2) + norm.ppf(POWER)
    rows = []
    for k in (8, 12, 30, 50):
        m = 4 * k
        for share in (None, 0.05, 0.10, 0.25):
            m1 = 1 if share is None else max(1, round(share * m))
            mu = mde_bh(m, m1)
            rows.append(dict(compartments=k, tests=m, true_effects=m1, mde_bh_sd_units=mu,
                             z_threshold_bh=norm.isf(bh_threshold(mu, m, m1) / 2), compass_sd_units=compass,
                             ratio=mu / compass))
    tab = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    tab.to_csv(OUT / "mde_tiers.csv", index=False)
    print(tab.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
