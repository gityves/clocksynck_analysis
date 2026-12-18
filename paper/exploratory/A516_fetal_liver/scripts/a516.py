"""A516: the pooled fetal liver (A243 `liver:all`, 35 fetuses) read by compass stage 1 (LR') with the A438 composition
columns regressed out of each clock gene (`adjust`). Registered in docs/registered_experiments.md (A516).

    python a516.py [--jobs 2]     # runs: reference (no composition), primary, s2, s1, s3 -> output/<variant>/, calls.csv
    python a516.py --posthoc      # post hoc (E): reference with linear age only (the A478 / A502 adjustment), to
                                  # explain the reference-vs-A502 difference -> output/posthoc_age_linear/, posthoc.csv
"""
from __future__ import annotations

import argparse
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync.config import limit_threads

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/natexp/fetal_organs_pooled")
COMP = HERE.parents[1] / "A438_fetal_composition/output/power/composition_c_liver.csv"
CLASSES = ["hepatoblast", "erythroid", "myeloid", "megakaryocyte", "endothelium", "mesenchyme", "cholangiocyte"]
VARIANTS = {"reference": [], "primary": [f"primary_pc{i}" for i in (1, 2, 3)], "s2": [f"s2_pc{i}" for i in (1, 2, 3)],
            "s1": CLASSES, "s3": [f"s3_pc{i}" for i in range(1, 6)]}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--posthoc", action="store_true")
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    comp = pd.read_csv(COMP, index_col=0)
    s = pd.read_csv(DATA / "samples.csv").set_index("id").loc[comp.index]  # the 35 A243 / A438 liver units
    s["donor"] = s.fetus.astype(str) + "@" + s.cohort.astype(str)
    assert s.donor.is_unique and len(s) == 35
    s = s.join(comp)
    s["age_weeks2"] = (s.age_weeks - s.age_weeks.mean()) ** 2
    rows = []
    runs = {"posthoc_age_linear": None} if a.posthoc else VARIANTS
    for name, cols in runs.items():
        age = ["age_weeks"] if cols is None else ["age_weeks", "age_weeks2"]
        don = s.set_index("donor")[age + (cols or [])]
        out = OUT / name
        log(f"{name}: adjust {list(don.columns)}")
        res = cs.compass(DATA / "pseudobulk.parquet", donor="donor", compartment="organ", samples=s, stratum="cohort",
                         donors=don, adjust=list(don.columns), anchors=None, sampling="around the clock",
                         mode="paper", seed=0, n_jobs=a.jobs, out_dir=out)
        res.to_dir(out)
        p = res.pattern.loc["liver"]
        rows.append(dict(variant=name, n=int(p.n), LR=p.LR, p_gene=p.p_gene, p_shape=p.p_shape, p_LR=p.p_LR,
                         pattern=p.pattern, beats_gene_sets=bool(p.get("beats_gene_sets", False)),
                         gene_sets_readable=p.get("gene_sets_readable", np.nan), p_LR_core=p.get("p_LR_core", np.nan),
                         **{c: p[c] for c in p.index if "q95" in c or "beaten" in c}))
        pd.DataFrame(rows).to_csv(OUT / ("posthoc.csv" if a.posthoc else "calls.csv"), index=False)
    log("done")


if __name__ == "__main__":
    main()
