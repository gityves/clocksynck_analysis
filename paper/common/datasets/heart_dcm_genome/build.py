"""Dilated cardiomyopathy vs normal hearts, left ventricle (Reichart 2022), all genes: genome-wide twin of `heart_dcm`.
Raw input $SCCC_DATA/atlas_wg/reichart2022_dcm (all-gene Census group pseudobulk). Twin of `heart_dcm`: same groups, classes, left-ventricle filter, majority assay, minimum cells and donor rules
(`_atlas/heart.py` with `root=C.ATLAS_WG`), every gene instead of the 14 clock genes. Choices: see `_atlas/heart.py`.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_atlas"))
import census as C  # noqa: E402
import heart as M  # noqa: E402

DATASET = "heart_dcm"


def build(donors=None, genes="all"):
    """(pb, donors) of every gene; `donors`: slice (Census donor ids)."""
    return M.build(DATASET, donors, "all", root=C.ATLAS_WG)
