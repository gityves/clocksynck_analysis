"""Pooled open MASLD liver cohorts (GSE202379, GSE289173, GSE244832, GSE256398), unit = patient, all genes: genome-wide twin of
`masld_pooled` (same patients, classes, >= 20 cells, stratum = study, donor table); donor x class pseudobulks of every gene.
Raw input: `$SCCC_DATA/masld/<GSE>/pseudobulk_genome` (all-gene group pseudobulks, sparse; built by
`exploratory/A479_disease_scan/scripts/build_masld_genome.py`, which repeats the grouping of the legacy panel builders
without the gene panel; checked against `pseudobulk`: same groups, n_cells, depth, panel counts).
Choices: see `_atlas/heldout.py`, plus: genes are canonical symbols (duplicated symbols keep their first column), only genes
annotated in all four studies are kept, genes without a count in the table are dropped (the clock genes stay).
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_atlas"))
import heldout as M  # noqa: E402

DATASET = "masld_pooled"


def build(donors=None, genes="all"):
    """(pb, donors) of every gene; `donors`: slice (see `_atlas/heldout.py`)."""
    pb, d = M.build(DATASET, donors, "all", sub="pseudobulk_genome")
    head = ["donor", "compartment", "stratum", "n_cells", "depth"]
    g = [c for c in pb.columns if c not in head]
    keep = (pb[g].sum() > 0).to_numpy() | pb[g].columns.isin(M.C.GENES)
    return pb[head + [c for c, k in zip(g, keep) if k]], d
