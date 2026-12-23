"""A568, the registered secondary question on the hour of death (GSE202537, 36 controls and 36 persons with psychosis, three striatal
regions): does the time the regions share follow the recorded hour of death in controls, and as well in psychosis?

Internal time: the donor's shared state (compass's host: every region, each group its own baseline), its phase. Per group `link` of
`clocksync.timed.agreement` (0 chance, 1 perfect) against the recorded hour. Difference controls minus psychosis: two-sided p from 5,000
exchanges of the group labels on fixed phases, 95 % interval from 2,000 bootstraps of donors within group; and the same difference on 200
matched and 200 stress-responsive gene sets (the host refitted on each set), since agonal state and drugs also vary with the hour.

    python hour_of_death.py [--jobs 6]      # output/hour_of_death/{by_group,sets}.csv
"""
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

import clocksync as cs
import scan
from clocksync._core import host as core
from clocksync.compass import gene_sets
from clocksync.config import limit_threads
from clocksync.groups import with_group_baselines
from clocksync.stats import HOURS
from clocksync.timed import agreement

OUT = scan.OUT / "hour_of_death"


def phases(table, waveform, donors):
    d = cs.Dataset(table, anchors=sorted(table.compartment.unique()), donors=donors, waveform=waveform)
    host = core.host(d.data, d.anchors)
    return pd.Series(np.angle(host.f[:, 0] + 1j * host.f[:, 1]), index=pd.Index(np.asarray(host.donors).astype(str)))


def resultant(phase, hour):
    return abs(np.exp(1j * (phase - hour / HOURS)).mean())


def link(phase, hour, seed=0, n=400):
    """R corrected for chance, as `timed.agreement` (which returns more and is slower)."""
    rng = np.random.default_rng(seed)
    chance = np.mean([resultant(phase, rng.permutation(hour)) for _ in range(n)])
    return (resultant(phase, hour) - chance) / (1 - chance)


def difference(phase, hour, case):
    return link(phase[~case], hour[~case]) - link(phase[case], hour[case])


def on_set(table, waveform, donors, hour, case):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    try:
        p = phases(table, waveform, donors).reindex(hour.index).to_numpy()
        return link(p[~case], hour.to_numpy()[~case]), link(p[case], hour.to_numpy()[case])
    except Exception:
        return np.nan, np.nan


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=6)
    jobs = parser.parse_args().jobs
    limit_threads(1)
    warnings.filterwarnings("ignore")
    table, donors = scan.load("hour_of_death")
    table = with_group_baselines(table, donors.arm)
    phase = phases(table, cs.gtex(), donors)
    hour = donors.tod.reindex(phase.index).astype(float)
    case = (donors.arm.reindex(phase.index) == "case").to_numpy()
    p, h = phase.to_numpy(), hour.to_numpy()
    rows = [dict(group=g, **agreement(p[m], h[m] / HOURS, n_perm=10000).to_dict()) for g, m in (("control", ~case), ("psychosis", case))]
    rng = np.random.default_rng(568)
    observed = difference(p, h, case)
    null = np.array([difference(p, h, rng.permutation(case)) for _ in range(5000)])
    boot = []
    for _ in range(2000):
        a, b = (rng.choice(np.flatnonzero(m), m.sum()) for m in (~case, case))
        boot.append(link(p[a], h[a], n=100) - link(p[b], h[b], n=100))
    families, _, note = gene_sets.draw(table, cs.gtex(), 200, 0)
    sets = [dict(family=f, control=x, psychosis=y) for f, waves in families.items()
            for x, y in Parallel(n_jobs=jobs)(delayed(on_set)(table, w, donors, hour, case) for w in waves)]
    sets = pd.DataFrame(sets).assign(difference=lambda x: x.control - x.psychosis)
    sets.to_csv(OUT / "sets.csv", index=False)
    q = sets.groupby("family").difference.quantile(0.95)
    rows.append(dict(group="difference", link=observed, p_R=(1 + np.sum(np.abs(null) >= abs(observed))) / 5001, lo=np.quantile(boot, 0.025), hi=np.quantile(boot, 0.975),
                     **{f"{f}_q95": v for f, v in q.items()}, **{f"{f}_share_as_large": float((sets[sets.family == f].difference >= observed).mean()) for f in families}))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "by_group.csv", index=False)
    print(note, out.round(3).T.to_string(), sets.groupby("family")[["control", "psychosis", "difference"]].median().round(3).to_string(), sep="\n")


if __name__ == "__main__":
    main()
