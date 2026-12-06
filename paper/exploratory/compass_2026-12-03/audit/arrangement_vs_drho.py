"""Audit check C5b, summary: the between-arm arrangement (`check_arrangement.py`) and D_rho (`check_drho.py`) on the same
cohorts (gtexlike design, seeds 0-24, gene noise 0.05 and 0.35), with exact 95 % intervals of the call rates and a
one-sided Fisher test of each precision-loss scenario against the null, per noise level and pooled.

    python arrangement_vs_drho.py   ->  output/arrangement/vs_drho.csv
"""

import pandas as pd
from scipy.stats import binomtest, fisher_exact

from common import OUT


def read(path, stat):
    d = pd.read_csv(path, keep_default_na=False, na_values=[""])  # the scenario "null" is not a missing value
    d = d[(d.design == "gtexlike") & (d.seed < 25)]
    return d.assign(statistic=stat, called=d.p < 0.05)[["statistic", "tau", "scenario", "seed", "called"]]


def main():
    d = pd.concat([read(OUT / "arrangement" / "draws.csv", "arrangement"), read(OUT / "drho" / "draws.csv", "D_rho")])
    rows = []
    groups = list(d.groupby(["statistic", "tau"])) + [((k, "pooled"), g) for k, g in d.groupby("statistic")]
    for (stat, tau), g in groups:
        null = g[g.scenario == "null"].called
        for scen, h in g.groupby("scenario"):
            k, n = int(h.called.sum()), len(h)
            ci = binomtest(k, n).proportion_ci(method="exact")
            p = (fisher_exact([[k, n - k], [int(null.sum()), len(null) - int(null.sum())]], alternative="greater").pvalue
                 if scen != "null" else float("nan"))
            rows.append(dict(statistic=stat, tau=tau, scenario=scen, n=n, called=k, rate=k / n, ci_lo=ci.low,
                             ci_hi=ci.high, fisher_p_vs_null=p))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "arrangement" / "vs_drho.csv", index=False)
    print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
