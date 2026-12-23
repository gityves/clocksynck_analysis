"""A565: genome-wide donor x class tables of the three PsychAD cohorts (the builders of `psychad_*_genome`, saved
with their rule stamp). No statistic; checks the clock-gene columns against the clock-gene table.

    python build_genome.py psychad_radc_genome psychad_hbcc_genome psychad_mssm_genome
"""

import sys
from pathlib import Path

import numpy as np

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER))
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402

limit_threads(1)
for name in sys.argv[1:]:
    print("building", name, flush=True)
    pb, donors = data._builder(name).build()
    data.save(name, pb, donors)
    twin, _ = data.load(name.replace("_genome", ""))
    a = twin.set_index(["donor", "compartment"]).sort_index()
    b = pb.set_index(["donor", "compartment"]).sort_index()
    common = a.index.intersection(b.index)
    genes = [g for g in ("ARNTL", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "CLOCK")]
    diff = np.abs(a.loc[common, genes].to_numpy(float) - b.loc[common, genes].to_numpy(float)).max()
    print(name, pb.shape, "rows twin", len(a), "common", len(common), "max clock diff", diff,
          "ARNTL nonzero", round(float((pb.ARNTL > 0).mean()), 3), flush=True)
