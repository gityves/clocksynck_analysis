"""B1 companion quantities from an A294b output folder (tissues.csv, tests.csv): raw slope of log own variance on
log S, fold-ranges of S and D = 2 psi, implied phase scatter (as `presentation/scripts/organs_departure_compute.py`:
sqrt(D / (2 S)) * 24 / (2 pi) h, body tissues = all but Whole Blood and Testis). Aggregates only.

    python b_a294_derived.py [folder]   # default: the published A294_floor/output
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import theilslopes

H = 24 / (2 * np.pi)
PUBLISHED = Path(__file__).resolve().parents[2] / "A294_floor" / "output"


def derived(folder: Path, write: bool = True) -> pd.Series:
    t = pd.read_csv(folder / "tissues.csv", index_col="tissue")
    tests = pd.read_csv(folder / "tests.csv").set_index("test")
    ph = np.sqrt(t.own / (2 * t.S)) * H
    body = ph.drop(index=["Whole Blood", "Testis"], errors="ignore")
    h1, h2 = tests.loc["H294.1"], tests.loc["H294.2"] if "H294.2" in tests.index else None
    s = pd.Series(dict(
        tissues=len(t), median_log_ratio=h1.median_log_ratio, lo90=h1.lo90, hi90=h1.hi90, passes_h294_1=h1.passes,
        excess_slope=np.nan if h2 is None else h2.slope, excess_lo90=np.nan if h2 is None else h2.lo90,
        excess_hi90=np.nan if h2 is None else h2.hi90,
        raw_slope_log_own_on_log_S=float(theilslopes(np.log(t.own), np.log(t.S))[0]),
        matched_slope_log_floor_on_log_S=float(theilslopes(np.log(t.own_matched_median), np.log(t.S))[0]),
        S_fold=t.S.max() / t.S.min(), D_fold=t.own.max() / t.own.min(),
        phase_h_min=body.min(), phase_h_max=body.max(), phase_h_min_tissue=body.idxmin(), phase_h_max_tissue=body.idxmax()))
    if write:
        s.to_frame("value").to_csv(folder / "b1_derived.csv")
    print(s.to_string(), flush=True)
    return s


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else PUBLISHED
    derived(folder, write=folder.resolve() != PUBLISHED.resolve())
