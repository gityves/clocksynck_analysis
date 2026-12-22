"""A560: is the later clock of myeloid cells in inflamed Crohn's ileum there in resident macrophages, with their mix held constant?

Design of A479 `crohn_inflamed` (healthy against inflamed, matched on age and sex); the myeloid compartment is replaced by the pseudobulk of
`build_a560.py` and may not be an anchor. Declared test: its offset.

    python a560.py power                 # no estimate read: output/power/
    python a560.py score --set resident|mixed0..mixed4 [--jobs 4]
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "A479_disease_scan" / "scripts"), str(HERE.parents[2]), str(HERE.parents[2] / "common/datasets/_atlas")]
import census  # noqa: E402
import pandas as pd  # noqa: E402
import scan  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

NAME = "ileum:macrophage"


def design(cells: str) -> dict:
    options = scan.DESIGNS["crohn_inflamed"]()
    table = options["data"]
    donors = options["donors"]
    o, X = census.read(census.ATLAS_WG / "ibdverse_macrophage", "all", None)
    X = X.loc[:, ~X.columns.duplicated()]
    o, X = o.reset_index(drop=True), X.reset_index(drop=True)
    donor = "ibdverse:" + o.donor_id.astype(str)
    case = donor.map(donors.ibd_crohn_inflamed)
    condition = o.tissue.astype(str).str.split("|").str[1]
    keep = (o.cell_type.astype(str) == cells) & (((case == "control") & (condition == "healthy")) |
                                                 ((case == "case") & (condition == "crohn_inflamed")))
    new = X[keep].reindex(columns=[c for c in table.columns if c in X.columns], fill_value=0.0)
    new = new.assign(donor=donor[keep], compartment=NAME, n_cells=o.n_cells[keep].astype(int), depth=o.depth[keep].astype(float))
    assert not new.donor.duplicated().any()
    if "stratum" in table:
        new["stratum"] = new.donor.map(table.drop_duplicates("donor").set_index("donor").stratum)
    new = new[new.donor.isin(table.donor)]
    missing = [c for c in table.columns if c not in new.columns]
    assert not set(missing) & set(cs.gtex().genes), missing[:5]
    new = new.reindex(columns=table.columns, fill_value=0.0)
    print(new.donor.map(donors.ibd_crohn_inflamed).value_counts().to_dict(), "genes missing:", len(missing), flush=True)
    options["data"] = pd.concat([table[table.compartment != "ileum:myeloid"], new], ignore_index=True)
    return options | dict(declared=[(NAME, "offset")], exclude=[NAME])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("power", "score"))
    parser.add_argument("--set", default="resident")
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    limit_threads(1)
    options = design(a.set)
    data = options.pop("data")
    out = HERE.parent / "output" / ("power" if a.stage == "power" else a.set)
    result = cs.compass(data, mode="paper", seed=0, n_jobs=a.jobs, out_dir=out, power_only=a.stage == "power", **options)
    row = result.details.comparison.loc[NAME]
    wanted = ["donors_control", "donors_case", "mde_offset", "sd_null_offset"]
    if a.stage == "score":
        wanted += ["offset_diff_h", "offset_diff_h_lo", "offset_diff_h_hi", "p_offset", "z_offset", "offset_gene_sets_z95", "call_offset"]
    print(row[[c for c in wanted if c in row.index]].to_string())


if __name__ == "__main__":
    main()
