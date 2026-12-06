"""Audit, author's concern 3, per-axis summary of `check_noise_arms.py`: for each scenario, axis and role (anchors,
organs), the share of compartment-cohort readings per call state of compass `_classify` ("up", "down", "moves with gene
sets", "equivalent", "undecided"), and the median estimates of the log psi ratio, d* and the log z2 ratio. Then the
same call counts split by whether any gene set of the cohort failed (a failed set puts the family's q95 at +inf, so a
significant reading prints "moves with gene sets" whatever the sets show), with the number of such cohorts.

    python noise_arms_axes.py   ->  output/noise_arms/{axes_summary.csv, estimates_summary.csv, failures_summary.csv}
"""

import ast

import numpy as np
import pandas as pd

from common import ANCHORS, OUT

AXES = ("coupling", "volume", "noise", "offset")


def main():
    d = OUT / "noise_arms"
    calls = pd.read_csv(d / "calls.csv", keep_default_na=False, na_values=[""])
    calls["role"] = np.where(calls.compartment.isin(ANCHORS), "anchor", "organ")
    rows = []
    for (scen, role), g in calls.groupby(["scenario", "role"]):
        for a in AXES:
            share = g[f"call_{a}"].astype(str).value_counts(normalize=True)
            rows.append(dict(scenario=scen, role=role, axis=a, n=len(g), **share.to_dict()))
    ax = pd.DataFrame(rows).fillna(0.0)
    ax.to_csv(d / "axes_summary.csv", index=False)
    est = calls.groupby(["scenario", "role"])[["log_psi_ratio", "d_star", "log_z2_ratio"]].median()
    est["n"] = calls.groupby(["scenario", "role"]).size()
    est.to_csv(d / "estimates_summary.csv")
    draws = pd.read_csv(d / "draws.csv", keep_default_na=False, na_values=[""])
    f = draws.drop_duplicates(["scenario", "seed"])[["scenario", "seed", "failed_sets"]].copy()
    fails = f.failed_sets.map(ast.literal_eval)
    f["matched_failed"] = fails.map(lambda x: x["matched"][0])
    f["responsive_failed"] = fails.map(lambda x: x["responsive"][0])
    f["any_failed"] = (f.matched_failed > 0) | (f.responsive_failed > 0)
    m = calls.merge(f[["scenario", "seed", "any_failed"]], on=["scenario", "seed"])
    fs = pd.concat([m.groupby(["scenario", "any_failed"])[f"call_{a}"].value_counts().rename("count").reset_index()
                    .rename(columns={f"call_{a}": "call"}).assign(axis=a) for a in AXES], ignore_index=True)
    coh = f.groupby(["scenario", "any_failed"]).agg(cohorts=("seed", "size"), matched_failed=("matched_failed", "sum"),
                                                     responsive_failed=("responsive_failed", "sum")).reset_index()
    fs = fs.merge(coh, on=["scenario", "any_failed"])
    fs.to_csv(d / "failures_summary.csv", index=False)
    print(ax.round(3).to_string(index=False))
    print(est.round(3).to_string())
    print(coh.to_string(index=False))
    print(fs.pivot_table(index=["scenario", "any_failed", "axis"], columns="call", values="count", fill_value=0)
          .to_string())


if __name__ == "__main__":
    main()
