"""A475 Part 2 row 5.1 (A387 Part 2): tumour fibroblasts against the normal sample's stroma, one compass call over the
34 A227 cohorts (A387 `cohort_table`: 14 clock-gene pseudobulks, donor and stratum prefixed by cohort, stratum =
cohort x chemistry). Anchors = adjacent-normal fibroblasts, endothelium, mural cells; tumour fibroblasts a target.
The table holds the 14 clock genes only (as the A387 fits), so the gene-set companions are off (logged).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A475_compass_port_followup/scripts/p_51_tumour_fibroblast.py
"""
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
sys.path.insert(0, str(HERE.parents[1] / "A387_tumour_full_model/scripts"))
import a387 as R  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

limit_threads(1)
t0 = time.time()
T = [R.cohort_table(s) for s in R.M.cohort_list(False)]
T = pd.concat([t for t in T if t is not None and len(t)], ignore_index=True)
print(f"table {T.shape}, {T.donor.nunique()} patients, {T.stratum.nunique()} strata, "
      f"{time.time() - t0:.0f} s", flush=True)
print(T.groupby("compartment").donor.nunique(), flush=True)
t1 = time.time()
res = cs.compass(T, donor="donor", compartment="compartment", stratum="stratum", anchors=R.ANCHORS,
                 sampling="hospital hours", gene_sets=False, mode="fast", seed=0, n_jobs=1,
                 out_dir=OUT / "p51_tumour_fibroblast")
print(res.summary(), flush=True)
pd.DataFrame([dict(name="p51_tumour_fibroblast", seconds=round(time.time() - t1), n_jobs=1)]).to_csv(
    OUT / "timing_p2.csv", mode="a", header=not (OUT / "timing_p2.csv").exists(), index=False)
