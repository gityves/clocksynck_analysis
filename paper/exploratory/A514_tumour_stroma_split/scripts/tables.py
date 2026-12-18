"""A514: genome-wide pseudobulk tables of the A387 cohorts (same donors, compartments, strata, cells and canonical symbols
as the 14-gene tables of `a387.cohort_table`), the input of gene-set companions in `clocksync.compass`.

The rows are those of `a387.cohort_table(study)` (A227 / A149 / A226 rules: >= 50 cells, sample median UMI >= 1,500,
compartment kept if in >= 60 % of patients or >= 6, malignant cells from the stored / new copy-number calls). Their counts
are rebuilt genome-wide from the same cells by `cancer_sc.build.build(..., genes="all", compartments=...)`: non-malignant
compartments from the label pass without calls, `tumour:malignant` from the pass with calls.
"""
from __future__ import annotations

import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parents[3]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "common" / "datasets"))
for p in ("A387_tumour_full_model/scripts", "A227_tme_compartment_pairing/scripts", "A149_paired_tumour_normal/scripts",
          "A151_fibroblast_pairing/scripts", "A226_stroma_pairing_confirm/scripts", "A336_two_readouts/scripts"):
    sys.path.insert(0, str(EXP / p))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a149_lib as L  # noqa: E402
import a387  # noqa: E402
import compute_a227 as M  # noqa: E402
from cancer_sc import build as B  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from cancer_common import studies as ST  # noqa: E402

META = ["donor", "compartment", "stratum", "n_cells", "depth"]


def cohort_table(study):
    """The 14-gene table of the cohort (`a387.cohort_table`), or None if the cohort cannot be built."""
    return a387.cohort_table(study)


def cohort_table_genome(study, pb14=None):
    """Genome-wide table of one A387 cohort: columns donor / compartment / stratum / n_cells / depth (as
    `a387.cohort_table`, donor = `study|patient`, stratum = `study|chemistry`), then one count column per canonical gene
    symbol. None if the 14-gene table cannot be built. `pb14`: that table, if already built."""
    limit_threads(1)
    pb14 = cohort_table(study) if pb14 is None else pb14
    if pb14 is None or not len(pb14):
        return None
    pre = study + "|"
    comps = sorted(set(pb14.compartment))
    mal = [c for c in comps if c == B.MAL]
    other = [c for c in comps if c != B.MAL]
    parts = []
    if other:
        parts.append(B.build(study, cnv=False, compartment_rule=False, genes="all", compartments=other)[0])
    if mal:
        calls = L.new_calls(study) if study in L.NEW else ST.read_calls(study)
        parts.append(B.build(study, cnv=True, calls=calls, compartment_rule=False, genes="all", compartments=mal)[0])
    G = pd.concat(parts, ignore_index=True)
    G = G[(G.n_cells >= B.MIN_CELLS) & G.compartment.isin(comps)]
    G["donor"] = pre + G.donor.astype(str)
    # stratum of the 14-gene table (an older stored table of a cohort can carry an empty chemistry that a rebuild fills in)
    G["stratum"] = G.set_index(["donor", "compartment"]).index.map(
        pb14.set_index(["donor", "compartment"]).stratum.to_dict()).to_numpy()
    genes = [c for c in G.columns if c not in META]
    return G[META + genes].sort_values(["donor", "compartment"]).reset_index(drop=True)
