"""A546 post hoc reporting: per-tissue scan, obese vs lean, fast deaths without ventilation.

Reads the scored observed d* (`output/score/tissues.csv`) and the cached per-tissue label nulls
(`output/draws/null_obese_fast.npy`, 1000 replicates x tissues x [d*, offset]; same draws as the A546 score run, no new
permutations). Per tissue: two-sided permutation p (A164 `p2`), Benjamini-Hochberg q over the 20 tissues, null SD.
Post hoc: the choice of reporting the scan with BH over all tissues was made after seeing A546 (user, 2026-12-21).
Output: `output/score/tissue_scan.csv` (aggregates only).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a546  # noqa: E402  (gives the A164 helpers through the same import path as the score run)

OUT = HERE.parent / "output"


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def main():
    T = pd.read_csv(OUT / "score" / "tissues.csv")
    T = T[T.design == "obese"].reset_index(drop=True)
    null = np.load(OUT / "draws" / "null_obese_fast.npy")[:, :, 0]
    assert null.shape[1] == len(T), (null.shape, len(T))
    T["null_sd"] = np.nanstd(null, axis=0, ddof=1)
    T["p_perm"] = [a546.A.p2(e, null[:, k]) for k, e in enumerate(T.d_star)]
    T["q_bh"] = bh(T.p_perm)
    cols = ["tissue", "n_sets", "c_control", "c_case", "d_star", "null_sd", "p_perm", "q_bh"]
    T = T[cols].sort_values("p_perm")
    T.to_csv(OUT / "score" / "tissue_scan.csv", index=False)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
