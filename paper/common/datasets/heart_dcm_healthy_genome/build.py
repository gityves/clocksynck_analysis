"""DCM cases (Reichart 2022) against the healthy heart_global donors, all genes: genome-wide twin of `heart_dcm_healthy`.
Raw input $SCCC_DATA/atlas_wg/{reichart2022_dcm,heart_global}. Twin of `heart_dcm_healthy`: same groups, classes, left-ventricle filter, majority assay, minimum cells and donor rules
(`_atlas/heart.py` with `root=C.ATLAS_WG`), every gene instead of the 14 clock genes. Choices: see `_atlas/heart.py`.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_atlas"))
import census as C  # noqa: E402
import heart as M  # noqa: E402

DATASET = "heart_dcm_healthy"


def build(donors=None, genes="all"):
    """(pb, donors) of every gene; `donors`: slice (Census donor ids)."""
    return M.build(DATASET, donors, "all", root=C.ATLAS_WG)
