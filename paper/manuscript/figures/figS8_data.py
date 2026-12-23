"""Data of Figure S8 C, D: the internal time of every donor of GSE202537 (public; not GTEx) against the recorded hour of death (A568).

    python figS8_data.py     # data/figS8_hours.csv
"""
import sys

import clocksync as cs
from _common import DATA, EXP

sys.path.insert(0, str(EXP / "A568_psych_regions_compass/scripts"))
import hour_of_death as H  # noqa: E402
import scan  # noqa: E402
from clocksync.groups import with_group_baselines  # noqa: E402
from clocksync.stats import HOURS  # noqa: E402

if __name__ == "__main__":
    table, donors = scan.load("hour_of_death")
    phase = H.phases(with_group_baselines(table, donors.arm), cs.gtex(), donors)
    out = donors.loc[phase.index, ["arm", "tod"]].assign(internal_h=(phase * HOURS) % 24).sort_values(["arm", "tod"]).reset_index(drop=True)
    out.to_csv(DATA / "figS8_hours.csv", index=False)
    print(out.groupby("arm").describe().round(2).T.to_string())
