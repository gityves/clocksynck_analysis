"""A633, before any test: which factors and cue genes can be read in which cell types. Levels only; no clock state is read here.

    python inventory633.py        # ../output/{inventory_units,inventory_factors}.csv
"""
import sys
import time
import warnings
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A632_organ_or_cell/scripts")]
import cells632 as K  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync._core.controls import CLOCK_LIKE  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from common import tf_activity as F  # noqa: E402

OUT = HERE.parents[1] / "output"
if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(6)
    t0 = time.time()
    B = F.binding("hg38")
    clock = set(CLOCK_LIKE) | set(CLOCK_GENES)
    print("factors", B.shape[1], "genes bound", B.shape[0], "| clock and clock-like genes left out", len(clock), sorted(clock))
    back = set(K.C.EXCLUDED) - clock
    genes = pd.Index([g for g in B.index if g not in clock])
    rows = []
    for k, n in enumerate([*K.S.ATLASES, *K.MORE]):
        A = K.Atlas(n, SimpleNamespace(genes=genes), k, still=list(genes))
        for u in A.u:
            good = u["good"]
            rows.append(dict(atlas=n, organ=A.organ or n.split()[0], cell=u["cell"], family=u["family"], donors=len(u["donor"]), free=u["free"], genes=int(good.sum()), cue_genes=int((good & genes.isin(back)).sum()), clock_genes=len(set(CLOCK_GENES) & u["keep"])))
        print(f"{time.time() - t0:.0f} s", n, len(A.u), flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "inventory_units.csv", index=False)
    pd.set_option("display.width", 200, "display.max_rows", 300)
    print(r.to_string(index=False))
    q = B.loc[genes]
    f = pd.DataFrame(dict(bound=(q > 0).sum(), cue_genes=(q.loc[q.index.isin(back)] > 0).sum()))
    z = (q - q.mean()) / q.std()
    c = np.corrcoef(z.to_numpy().T)
    np.fill_diagonal(c, 0)
    f["nearest"], f["r"] = [q.columns[i] for i in c.argmax(1)], c.max(1)
    f.to_csv(OUT / "inventory_factors.csv")
    CUE = ["NR3C1", "HSF1", "SRF", "CREB1", "CRTC2", "FOS", "JUN", "JUNB", "HIF1A", "RELA", "STAT3", "STAT5A", "FOXO1", "FOXO3", "SREBF1", "SREBF2", "PPARA", "PPARG", "KLF4", "KLF5", "KLF15", "SMAD3", "YAP1", "TEAD1", "NFE2L2", "ATF4", "XBP1", "MEF2A", "TFEB", "RARA", "VDR", "AR", "ESR1", "ARNTL", "CLOCK", "NPAS2", "DBP", "HLF", "TEF", "NFIL3", "NR1D1", "RORA", "CRY1", "BHLHE40"]
    print(f.reindex([c for c in CUE if c in f.index]).round(2).to_string())
