"""A512 audit: before / after comparison of A403 (+A404), A403c, A426 and A427 P5 on the pool with the fixed lung de-duplication.

"Before" = the existing pre-erratum output CSVs (never the docs); "after" = the `_a512` folders written by the same scripts with
`A401_OUT_SUFFIX=_a512` (statistics, seeds and settings unchanged). A427 P5 is recomputed with the A427 code path
(`a427.p5_readouts`, `a427.analyse`: REML random effects, HKSJ) on the new A403c and A426 per-cancer rows; the A427 outputs are not
touched.

    python compare.py        -> ../output/{compare.csv, pool_counts.csv, p5_per_readout.csv, p5_per_cancer.csv}
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
A401 = EXP / "A401_cancer_timekeeping" / "output"
A427 = EXP / "A427_cancer_meta"
OUT = HERE.parent / "output"
sys.path.insert(0, str(A427 / "scripts"))
import a427  # noqa: E402

SNAP = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/_snapshots/a401_pre_dedup_2026-12-01/A401_cancer_timekeeping")
TAG = "_a512"
ROWS = []


def pair(section, rel_before, rel_after, keys, metrics, label=None):
    """Append one row per key x metric with the before / after values of two CSVs (`rel_*` relative to the A401 output folder)."""
    b, a = pd.read_csv(A401 / rel_before), pd.read_csv(A401 / rel_after)
    for k in keys:
        for d in (b, a):
            d[k] = d[k].astype(str)
    m = b.merge(a, on=keys, how="outer", suffixes=("_b", "_a"))
    for _, r in m.iterrows():
        for c in metrics:
            vb, va = r.get(f"{c}_b", np.nan), r.get(f"{c}_a", np.nan)
            row = dict(section=section, item=label(r) if label else "", metric=c, before=vb, after=va,
                       source_before=rel_before, source_after=rel_after)
            row.update({k: r[k] for k in keys})
            try:
                row["delta"] = float(va) - float(vb)
            except (TypeError, ValueError):
                row["delta"] = np.nan
            ROWS.append(row)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    comp = [f"{f}_{s}" for f in ("matched", "responsive") for s in ("median", "q05", "q95")]
    # A403
    pair("A403 tests", "score_a403_a405/a403_tests.csv", f"score_a403_a405{TAG}/a403_tests.csv", ["adjusted", "readout"],
         ["patients", "cohorts", "slope", "null_sd", "p_two_sided", "p_one_sided_negative", "p_registered", "p_holm", *comp,
          "beyond_companions", "passes"], label=lambda r: r.get("hypothesis_b", r.get("hypothesis_a", "")))
    pair("A403 per cancer (adjusted)", "score_a403_a405/a403_per_cancer.csv", f"score_a403_a405{TAG}/a403_per_cancer.csv",
         ["cancer", "readout"], ["patients", "cohorts", "slope", "null_sd", "p_two_sided"])
    pair("A404 tests", "score_a403_a405/a404_tests.csv", f"score_a403_a405{TAG}/a404_tests.csv", ["host", "readout", "target"],
         ["n", "coupling", "c_lo90", "c_hi90", "p_coupling", "q95_matched", "q95_responsive", "median_matched", "median_responsive",
          "above_both_q95", "p_holm", "passes"], label=lambda r: r.get("hypothesis_b", r.get("hypothesis_a", "")))
    # A403c
    pair("A403c C2 (loudness raw / phase_free)", "a403c/c2.csv", f"a403c{TAG}/c2.csv", ["loudness", "readout", "cancer"],
         ["patients", "cohorts", "slope", "lo90", "hi90", "boot_sd", "null_sd", "p_two_sided", *comp, "Q", "k", "I2", "fixed_effect"])
    pair("A403c C1 (R2 of loudness on host phase)", "a403c/c1.csv", f"a403c{TAG}/c1.csv", ["cancer"],
         ["patients", "r2", "matched_median", "matched_q95", "matched_percentile", "responsive_median", "responsive_q95", "responsive_percentile"])
    # A426
    pair("A426 H426.1", "a426/score/h426.csv", f"a426{TAG}/score/h426.csv", ["hypothesis"],
         ["patients", "strata", "slope", "null_sd", "p_one_sided_negative", "companion_n", "companion_median", "companion_q05", "companion_q95", "passes"])
    pair("A426 per cancer (phase-free loudness)", "a426/score/per_cancer.csv", f"a426{TAG}/score/per_cancer.csv", ["readout", "cancer"],
         ["patients", "cohorts", "slope", "lo90", "hi90", "boot_sd", "null_sd", "p_two_sided", "Q", "k", "I2", "fixed_effect"])
    pair("A426 descriptive", "a426/score/descriptive.csv", f"a426{TAG}/score/descriptive.csv", ["item"],
         ["patients", "strata", "slope", "null_sd", "p_one_sided_negative"])
    pair("A426 combination with A403c", "a426/score/combined.csv", f"a426{TAG}/score/combined.csv", ["item"],
         ["slope_a403c", "slope_a426", "combined", "combined_se"])
    # H426.1 bootstrap 90 % interval = pooled row of per_cancer (lo90, hi90 of the immune-hot phase-free slope): rows above
    # A427 P5
    cols = ["k", "cancers", "pooled", "ci_lo", "ci_hi", "p_hksj", "pi_lo", "pi_hi", "I2", "tau2", "Q", "Q_p", "classification"]
    before = pd.read_csv(A427 / "output" / "per_readout.csv").set_index("readout")
    R = a427.p5_readouts(A401 / f"a403c{TAG}" / "c2.csv", A401 / f"a426{TAG}" / "score" / "per_cancer.csv")
    pr, pc, _ = a427.analyse(R)
    pr.to_csv(OUT / "p5_per_readout.csv", index=False)
    pc.to_csv(OUT / "p5_per_cancer.csv", index=False)
    pr = pr.set_index("readout")
    for name in ("P5_colder_louder", "P5_colder_louder_A403c_alone"):
        for c in cols:
            ROWS.append(dict(section="A427 P5 (REML, HKSJ)", item=name, metric=c, before=before.loc[name, c], after=pr.loc[name, c],
                             source_before="A427_cancer_meta/output/per_readout.csv", source_after="A512_dedup_audit/output/p5_per_readout.csv",
                             delta=(float(pr.loc[name, c]) - float(before.loc[name, c])) if c not in ("cancers", "classification") else np.nan))
    pcb = pd.read_csv(A427 / "output" / "per_cancer.csv")
    for name in ("P5_colder_louder",):
        b = pcb[(pcb.readout == name)].set_index("cancer")
        a = pc[(pc.readout == name)].set_index("cancer")
        for cancer in sorted(set(b.index) | set(a.index)):
            for c in ("n", "effect", "se", "z_vs_companion", "holm_within_readout"):
                vb, va = b[c].get(cancer, np.nan), a[c].get(cancer, np.nan)
                ROWS.append(dict(section="A427 P5 per cancer (A403c + A426 combined)", item=name, cancer=cancer, metric=c, before=vb, after=va, delta=va - vb,
                                 source_before="A427_cancer_meta/output/per_cancer.csv", source_after="A512_dedup_audit/output/p5_per_cancer.csv"))
    C = pd.DataFrame(ROWS)
    lead = ["section", "item", "adjusted", "host", "loudness", "readout", "target", "hypothesis", "cancer", "metric", "before", "after", "delta",
            "source_before", "source_after"]
    C = C[[c for c in lead if c in C] + [c for c in C if c not in lead]]
    C.to_csv(OUT / "compare.csv", index=False)
    # pool counts
    diff = pd.read_csv(A401 / "dedup_erratum" / "pool" / "pool_diff.csv")
    cnt = pd.read_csv(SNAP / "power" / "counts.csv").set_index("cancer").patients.rename("pool_before")
    cut = diff.groupby("cancer").size().rename("removed")
    P = pd.concat([cnt, cut], axis=1).fillna(0).astype(int)
    P["pool_after"] = P.pool_before - P.removed
    for lab, f in (("hosts_before", "a403c/c1.csv"), ("hosts_after", f"a403c{TAG}/c1.csv")):
        c1 = pd.read_csv(A401 / f)
        P[lab] = c1[c1.cancer != "pooled"].set_index("cancer").patients
    pd.options.display.width = 250
    P.rename_axis("cancer").to_csv(OUT / "pool_counts.csv")
    print(P.to_string())


if __name__ == "__main__":
    main()
