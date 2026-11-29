"""A442 post hoc (2026-11-30, after the A442 score; descriptive, no test): ten-organ summaries of the scored outputs.

1. Per-type intervals and companion bands for the A442 organs (the A437 H437.1 rule, applied descriptively).
2. Family medians of offset, log gain and coupling over the ten organs (A429 + A442), per organ and pooled.
3. Lymphocyte and myeloid share of RNA (sum of pseudobulk depth) and of cells per donor, median over donors: an upper
   bound on what composition can do to a bulk readout (dissociated samples over-represent immune cells).

    $(conda info --base)/envs/sccc/bin/python paper/exploratory/celltype_organ_atlas/scripts/a442_posthoc.py
Outputs (`../output/a442/`): a442_posthoc_types.csv, a442_posthoc_families.csv, a442_posthoc_rna_share.csv. Aggregates only.
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
DATA = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "cells"
BATCHES = {"a429": ["lung", "kidney", "liver", "heart", "colon"],
           "a442": ["breast", "adipose", "pancreas", "small_intestine", "muscle"]}
HOURS = 24 / (2 * np.pi)


def wrap(x):
    return (x + 12) % 24 - 12


def circ_mean(x):
    return float(np.angle(np.mean(np.exp(1j * np.asarray(x) / HOURS))) * HOURS)


def families():
    lab = {b: pd.read_csv(OUT / ("" if b == "a429" else "a442") / f"{b}_labels.csv")
           .drop_duplicates(["organ", "fine_type"]).set_index(["organ", "fine_type"]).family for b in BATCHES}
    return pd.concat(lab.values())


def a442_types():
    t = pd.read_csv(OUT / "a442" / "a442_types.csv")
    b = pd.read_parquet(OUT / "a442" / "a442_boot.parquet")
    c = pd.read_parquet(OUT / "a442" / "a442_companions.parquet")
    rows = []
    for r in t.itertuples():
        bo = b[(b.organ == r.organ) & (b.type == r.type)].offset_h.dropna()
        lo, hi = r.offset_h + np.quantile(wrap(bo - r.offset_h), [0.05, 0.95])
        q05, q95 = np.quantile(c[(c.organ == r.organ) & (c.type == r.type)].offset_h.dropna(), [0.05, 0.95])
        ci = bool(lo > 0 or hi < 0)
        rows.append(dict(organ=r.organ, type=r.type, offset_h=r.offset_h, offset_lo=lo, offset_hi=hi, companion_q05=q05,
                         companion_q95=q95, ci_excludes_0=ci,
                         beyond_companions=ci and bool(r.offset_h < q05 or r.offset_h > q95)))
    return pd.DataFrame(rows)


def family_table(fam):
    a = pd.read_csv(OUT / "a437_types.csv").merge(pd.read_csv(OUT / "score_types.csv")[["organ", "type", "coupling"]],
                                                   on=["organ", "type"])
    b = pd.read_csv(OUT / "a442" / "a442_types.csv")
    t = pd.concat([a[["organ", "type", "offset_h", "log_gain", "coupling"]], b[["organ", "type", "offset_h", "log_gain", "coupling"]]])
    t["family"] = [("lymphocyte pool" if k == "lymphocytes" else fam.get((o, k), "unlabelled")) for o, k in zip(t.organ, t.type)]
    per = t.groupby(["organ", "family"]).agg(types=("type", "size"), offset_h=("offset_h", circ_mean),
                                              log_gain=("log_gain", "mean"), coupling=("coupling", "median")).reset_index()
    pooled = t.groupby("family").agg(types=("type", "size"), offset_h=("offset_h", "median"), log_gain=("log_gain", "median"),
                                     coupling=("coupling", "median")).reset_index().assign(organ="all (median over types)")
    spread = t.groupby("organ").offset_h.apply(lambda x: np.sqrt(-2 * np.log(np.abs(np.mean(np.exp(1j * x / HOURS))))) * HOURS)
    return pd.concat([per, pooled], ignore_index=True), spread.rename("circ_sd_h").reset_index()


def rna_share(fam):
    rows = []
    for batch, organs in BATCHES.items():
        for o in organs:
            p = pd.read_parquet(DATA / f"{batch}_celltype_map" / f"pseudobulk_{o}.parquet",
                                columns=["donor", "compartment", "depth", "n_cells"])
            p["family"] = ["lymphocyte pool" if c == "lymphocytes" else fam.get((o, c), "unlabelled") for c in p.compartment]
            row = dict(organ=o, donors=p.donor.nunique())
            for col, name in (("depth", "rna"), ("n_cells", "cells")):
                s = p.groupby(["donor", "family"])[col].sum().unstack(fill_value=0)
                s = s.div(s.sum(axis=1), axis=0)
                for f, short in (("lymphocyte pool", "lymphocyte"), ("myeloid/blood", "myeloid")):
                    v = s[f] if f in s else pd.Series(0.0, index=s.index)
                    row[f"{short}_{name}_median"] = float(v.median())
                    row[f"{short}_{name}_q90"] = float(v.quantile(0.9))
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    fam = families()
    d = OUT / "a442"
    a442_types().to_csv(d / "a442_posthoc_types.csv", index=False)
    per, spread = family_table(fam)
    per.merge(spread, on="organ", how="left").to_csv(d / "a442_posthoc_families.csv", index=False)
    rna_share(fam).to_csv(d / "a442_posthoc_rna_share.csv", index=False)
    print(per.round(2).to_string(), spread.round(2).to_string(), pd.read_csv(d / "a442_posthoc_rna_share.csv").round(3).to_string(),
          sep="\n\n")


if __name__ == "__main__":
    main()
