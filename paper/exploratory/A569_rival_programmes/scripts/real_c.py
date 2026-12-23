"""A569 Part C (descriptive, not blind): the rival test on every unit of A567. output/real_c.csv (aggregates only)"""
import time
import warnings

import numpy as np
import pandas as pd
import rival as R

A, rows, t0 = R.A, [], time.time()


def unit(name, group, X14, Xref, depth, strata, n_boot, rng, residual=None, y14=None):
    raw = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
    y, codes = A.centre(raw if y14 is None else y14, strata)
    alpha, ref, _ = A.offset_from(Xref, depth, raw.mean(0), strata, residual)
    row = dict(unit=name, group=group, n=len(y), strata=len(np.unique(codes)), reference_genes=ref.shape[1])
    if ref.shape[1] >= A.MIN_REF:
        q = A.centre(y - alpha[:, None], strata)[0]
        row |= dict(R.rival_test(q, row["strata"], 499, np.random.default_rng([569, len(rows)])), r_B=A.r_b(q))
    rows.append(row)
    print(f"{time.time() - t0:5.0f} s", {k: round(v, 3) if isinstance(v, float) else v for k, v in row.items()}, flush=True)
    pd.DataFrame(rows).to_csv(R.OUT / "real_c.csv", index=False)
    return row


if __name__ == "__main__":
    A.limit_threads(4)
    warnings.filterwarnings("ignore")
    A.unit = unit
    for source in (A.adults, A.lines, A.fetal, A.tumours):
        try:
            for _ in source(0, np.random.default_rng(0)):
                pass
        except Exception as e:  # noqa: BLE001 - one source that fails must not hide the others
            print("FAILED", source.__name__, type(e).__name__, e, flush=True)
    print(pd.DataFrame(rows).round(3).to_string())
