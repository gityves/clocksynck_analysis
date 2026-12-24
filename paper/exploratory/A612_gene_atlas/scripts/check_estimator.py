"""Simulated contexts with a known answer for `common/gene_link.py`: strengths, alikeness and kept share, with covariates, main axes, a noisy
state, an uneven spread of hours and a factor that the samples of one person share. No real data.

    python check_estimator.py       # ../output/check_estimator.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from common import gene_link as L  # noqa: E402

limit_threads(8)
G, RHO = 6000, .5                                                                    # genes; true alikeness of the two programmes


def context(name, persons, beta, h, rng, common, size, axes, daily, noisy=.6):
    n = len(persons)
    cov = rng.standard_normal((n, 4))
    load = rng.standard_normal((12, G)) * np.geomspace(1.2, .3, 12)[:, None]          # cell mix: a dozen axes
    mix = rng.standard_normal((n, 12)) + daily * h @ rng.standard_normal((2, 12))       # daily > 0: the cell mix itself cycles, which adds to the programme
    y = size * h @ beta + mix @ load * .3 + cov @ rng.standard_normal((4, G)) * .3 + common + rng.standard_normal((n, G))
    r = [h + noisy * rng.standard_normal((n, 2)) for _ in range(2)]
    return L.Context(name, persons, pd.DataFrame(y), r[0], h2=r[1], design=cov, axes=axes)


rows = []
for n, axes, daily in ((60, 0, 0), (60, 10, 0), (200, 0, 0), (200, 10, 0), (200, 10, .2)):
    for rep in range(40):
        rng = np.random.default_rng([612, n, axes, int(10 * daily), rep])
        base = rng.standard_normal((3, 2, G)) * .12
        ba, bb = base[0], RHO * base[0] + np.sqrt(1 - RHO**2) * base[1]
        t = rng.vonmises(0, .8, size=n)                                               # hours crowd together
        h = np.c_[np.cos(t), np.sin(t)] * rng.gamma(8, 1 / 8, n)[:, None]
        persons = np.arange(n).astype(str)
        body = rng.standard_normal((n, 3)) @ rng.standard_normal((3, G)) * .3          # shared by all samples of a person, not a clock
        a, b = context("a", persons, ba, h, rng, body, 1.0, axes, daily), context("b", persons, bb, h, rng, body, 1.0, axes, daily)
        t2 = rng.vonmises(1.0, 1.5, size=n)
        h2 = np.c_[np.cos(t2), np.sin(t2)] * .6
        c = context("c", (np.arange(n) + n).astype(str), ba, h2, rng, 0.0, .4, axes, 0)   # other persons, 0.4 of a's programme, a flatter clock
        genes, sets = np.arange(G), np.ones((G, 1))
        (Wa, Wc) = L.person_weights([a, c], 100, [612, rep])
        aa, bb_, ab = (L.Pair(x, y, genes, sets) for x, y in ((a, a), (b, b), (a, b)))
        ca = L.Pair(c, a, genes, sets)
        k = L.kept(ca.moments(Wc, Wa), aa.moments(Wa, Wa), c.S(Wc), a.S(Wa))[:, 0]
        al = L.alike(ab.moments(Wa, Wa), aa.moments(Wa, Wa), bb_.moments(Wa, Wa), a.S(Wa), b.S(Wa))[:, 0]
        true = np.sum(ba**2)
        rows.append(dict(persons=n, axes=axes, mix_cycles=daily, strength=L.strength(aa.moments(), a.S())[0, 0] / true, alike=al[0], alike_in=np.nanquantile(al[1:], .025) <= RHO <= np.nanquantile(al[1:], .975),
                         kept=k[0], kept_in=np.quantile(k[1:], .025) <= .4 <= np.quantile(k[1:], .975)))
T = pd.DataFrame(rows).groupby(["persons", "axes", "mix_cycles"]).agg(strength=("strength", "mean"), strength_sd=("strength", "std"), alike=("alike", "mean"), alike_sd=("alike", "std"), alike_covered=("alike_in", "mean"),
                                                        kept=("kept", "mean"), kept_sd=("kept", "std"), kept_covered=("kept_in", "mean")).reset_index()
T.to_csv(HERE.parents[1] / "output/check_estimator.csv", index=False)
print("truth: strength 1, alike", RHO, ", kept 0.4\n", T.round(3).to_string(index=False))
