"""A564 follow-up (post hoc, label E): the brain-death order against the gene sets, each under the null that keeps the strength of the
groups' clocks (the rule implemented in clocksync `compass.order.against_baseline`, branch order-null).

z = (D_rho - mean of the null) / SD of the null, for the clock and for 200 matched and 200 responsive sets. Aggregates only.

    PYTHONPATH=<clocksync with the new null>/src python brain_death_sets.py        # output/brain_death_sets.csv
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A558_group_baselines/scripts")]
import a558  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.compass import gene_sets as GS, order as O  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.groups import with_group_baselines  # noqa: E402

DRAWS = 1000


def read(table, waveform, base, arms):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    phases, rng = O.PairPhases(table, waveform), np.random.default_rng([0, 317])
    d, rho = O._d_rho(phases, phases(base), arms, rng)
    null = O._same_order_null(phases, base, arms, DRAWS, rng)
    return dict(D_rho=d, rho_first=rho[0], rho_second=rho[1], null_mean=null.mean(), z=O._z(d, null), p=(1 + (null >= d).sum()) / (1 + len(null)))


def main():
    print("clocksync", cs.__file__)
    data, options = a558.design("brain_death")
    levels, baseline, labels = options["levels"], options["baseline"], options["groups"]
    labels = options["donors"][labels] if isinstance(labels, str) else pd.Series(labels)
    labels = labels.dropna().set_axis(labels.dropna().index.astype(str))
    labels = labels[labels.isin([*levels, baseline])]
    table = data.assign(donor=data.donor.astype(str))
    table = with_group_baselines(table[table.donor.isin(labels.index)].reset_index(drop=True), labels)
    base, *arms = (labels.index[labels == v].to_numpy() for v in (baseline, *levels))
    wf = cs.gtex()
    sets, missing, note = GS.draw(table, wf, 200, 0)
    print({k: len(v) for k, v in sets.items()}, missing, note)
    keys = ["donor", "compartment", "stratum", "depth"]
    jobs = [("clock", wf)] + [(k, w) for k, v in sets.items() for w in v]
    out = Parallel(8)(delayed(read)(table[keys + list(w.genes)], w, base, arms) for _, w in jobs)
    out = pd.DataFrame(out).assign(family=[k for k, _ in jobs])
    out.to_csv(HERE.parents[1] / "output/brain_death_sets.csv", index=False)
    print(out[out.family == "clock"].round(4).to_string())
    print(out.groupby("family").z.quantile([0.5, 0.95, 1.0]).unstack().round(2).to_string())


if __name__ == "__main__":
    main()
