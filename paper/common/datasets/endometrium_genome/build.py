"""Human endometrium (GSE266265; endometriosis vs control), all genes: genome-wide twin of `endometrium` (same groups, classes,
stratum = `10x|<menstrual phase>`, >= 20 cells, labels and healthy rule; donor table of the clock-gene build).
Raw input `$SCCC_DATA/geo/GSE266265/pseudobulk_genome` (group pseudobulk of every gene, built from the `stream_rds.py` export by
`exploratory/A479_disease_scan/scripts/build_endometrium_genome.py` with the rules of the legacy `build_endometrium.py`).
Choices: see `endometrium/build.py`; genes are canonical symbols, first column of a duplicated symbol, genes without a count in
the table dropped (the clock genes stay).
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_atlas"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "endometrium"))
import pandas as pd
import census as C  # noqa: E402
import organ as O  # noqa: E402
import build as E  # noqa: E402  (endometrium/build.py)

DATASET = E.DATASET
PATH = C.GEO / "GSE266265" / "pseudobulk_genome"


def build(donors=None, genes="all"):
    """(pb, donors) of every gene; `donors`: slice (sample ids)."""
    d = E._donors()
    labs = E._labels(d)
    keep = labs["endometriosis"].index
    if donors is not None:
        keep = keep[keep.isin([f"{E.DS}:{x}" for x in donors])]
    o, X, names = C.read_sparse(PATH, donors)
    F = O.groups(O.Spec(PATH, E.DS, "endometrium", E.CLASSES), read=(o, pd.DataFrame(index=range(len(o)))))
    pb = C.sum_groups_sparse(F, X, names, keep, 20, "batch", None)
    extra = {k: v.rename(k) for k, v in labs.items()}
    if donors is None:
        extra["healthy"] = O.flag(O.healthy_members(pb, d.index[d.disease == "normal"], 20))
    return O.finish(pb, d, extra, cols=("disease", "grade"))
