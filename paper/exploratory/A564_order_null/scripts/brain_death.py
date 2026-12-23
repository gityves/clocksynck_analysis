"""A564, the registered follow-up (post hoc, label E): the admissible rule applied to brain death.

Table, groups and own group baselines as the compass run of A558 (`brain_death`). Statistic: D_rho raw at equal arm size, as in the
simulation. Nulls: label permutations (the rule of A317, shown not to be admissible) and `strength` (every group keeps its own pair |r|
and has the reference group's phases). Repeated over seeds, because arms are subsampled; without blood and leaving out one tissue
at a time. GTEx: aggregates only.

    python brain_death.py        # output/brain_death.csv
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A558_group_baselines/scripts")]
import a558  # noqa: E402
import sim as S  # noqa: E402
from clocksync import groups as G  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

N_PERM, N_NULL, SEEDS = 999, 1999, 5


def read(table, arms, seed, permute=True):
    ref, first, second = arms
    ph = S.O.PairPhases(table, S.gtex())
    order, rng = ph(ref), np.random.default_rng([564, seed])
    raw, rho, _ = S.O._d_rho(ph, order, [first, second], rng)
    drawn = S.strength_null(ph, ref, first, second, N_NULL, rng)
    drawn = drawn[np.isfinite(drawn)]
    out = dict(seed=seed, pairs=int(order.notna().sum()), rho_first=rho[0], rho_second=rho[1], D_rho=raw, null_mean=drawn.mean(), null_q95=np.quantile(drawn, 0.95),
               p_strength=(1 + (drawn >= raw).sum()) / (1 + len(drawn)))
    if permute:
        pool, null = np.concatenate([first, second]), []
        for _ in range(N_PERM):
            p = rng.permutation(pool)
            null.append(S.O._d_rho(ph, order, [p[:len(first)], p[len(first):]], rng)[0])
        out["p_labels"] = (1 + np.sum(np.array(null) >= raw)) / (1 + len(null))
    return out


def main():
    limit_threads(4)
    warnings.filterwarnings("ignore")
    data, options = a558.design("brain_death")
    levels, base, labels = options["levels"], options["baseline"], options["groups"]
    donors = options.get("donors")
    if isinstance(labels, str):
        labels = donors[labels] if donors is not None and labels in donors else data.drop_duplicates("donor").set_index("donor")[labels]
    labels = pd.Series(labels).dropna()
    labels.index = labels.index.astype(str)
    labels = labels[labels.isin([*levels, base])]
    table = data.assign(donor=data.donor.astype(str))
    table = table[table.donor.isin(labels.index)].reset_index(drop=True)
    print("options", sorted(options), "levels", levels, "baseline", base, labels.value_counts().to_dict(), "compartments", table.compartment.nunique())
    group = table.donor.map(labels).astype(str)
    table["stratum"] = (table.stratum.astype(str) + "|" if "stratum" in table else "") + group  # every group its own baseline
    arms = [labels.index[labels == v].to_numpy() for v in (base, *levels)]
    rows = [dict(tissues="all", **read(table, arms, s)) for s in range(SEEDS)]
    blood = [c for c in table.compartment.unique() if "Blood" in c]
    rows += [dict(tissues="without blood", **read(table[~table.compartment.isin(blood)].reset_index(drop=True), arms, s)) for s in range(SEEDS)]
    rows += [dict(tissues=f"without {c}", **read(table[table.compartment != c].reset_index(drop=True), arms, 0, permute=False)) for c in sorted(table.compartment.unique())]
    out = pd.DataFrame(rows)
    out.to_csv(HERE.parents[1] / "output/brain_death.csv", index=False)
    print(out.round(4).to_string())


if __name__ == "__main__":
    main()
