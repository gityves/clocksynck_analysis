"""TAURUS (Thomas et al. 2024; Zenodo 13768607) inflamed vs non-inflamed gut biopsies, all genes: genome-wide twin of `taurus`
(same 216 biopsies, 7 classes, majority assay, >= 20 cells, stratum = gut site, same donor table).
Raw input: `$SCCC_DATA/ibd/TAURUS/pseudobulk/pseudobulk_all.h5ad` (sample x class sums of every gene, 1509 x 33075, built by
desync/validation/paired_damping/scripts/build_taurus_all.py with the A45 class map; same rows, n_cells and panel counts as
`pseudobulk.h5ad`, checked at build) with the group obs of `pseudobulk.h5ad`. `ibd/TAURUS/pseudobulk_genome/` is a different
object (604 rows, 470k cells) and is not used.
Choices: see `_atlas/heldout.py`; genes are canonical symbols (BMAL1 -> ARNTL), first column of a duplicated symbol, genes
without a count in the table dropped (the clock genes stay).
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_atlas"))
import heldout as M  # noqa: E402

DATASET = "taurus"


def build(donors=None, genes="all"):
    """(pb, donors) of every gene; `donors`: slice (TAURUS sample ids)."""
    return M.build(DATASET, donors, "all", genome=True)
