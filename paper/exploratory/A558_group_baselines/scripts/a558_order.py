"""A558, third extension: the label permutations of A317 (brain death, organ order) with each group's own baseline.

A317 centres each group before it reads the pair phases, but its permuted groups mix organ donors and post-mortem donors whose mean states
differ. Here every donor's state is centred on the mean of the true group (tissue by tissue) before labels are permuted. The estimate and the
gene-set thresholds do not use the permutations. GTEx: aggregates only.

    python a558_order.py
Output: ../output/order_a317.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A317_braindeath_confirm" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import score_a317 as A  # noqa: E402
from score_a317 import B, H, gtex  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402


def own_baseline(Z, M, groups):
    """States centred within each group and tissue, over the donors that have the tissue."""
    Z = Z.copy()
    for g in groups:
        Z[g] -= M[g] * (Z[g].sum(0) / np.maximum(M[g].sum(0), 1))
    return Z


def main():
    limit_threads(1)
    T = H.Tissues(200, 0)
    T.build_states(np.random.default_rng(1), 0, real=True)
    cohort = gtex.phenotypes(B.PH_COLS).reindex(T.donors).COHORT.to_numpy()
    fast, h0 = T.group_donors("fast"), T.group_donors("vent")
    od, pm = h0[cohort[h0] == B.OPO], h0[cohort[h0] == B.PM]
    pooled, M = A.raw(T, "clock", 0, T.R)
    rows = []
    for baselines, Z in (("pooled", pooled), ("group", own_baseline(pooled, M, (od, pm)))):
        rng = np.random.default_rng(A.SEED)  # the draws and permutations of A317
        draws = [rng.choice(od, len(pm), replace=False) for _ in range(A.N_DRAWS)]
        mask = B.pair_mask(M, fast, pm, *draws[:1]) & B.pair_mask(M, od)
        null = []
        for _ in range(A.N_PERM):
            p = rng.permutation(h0)
            null.append(A.rho(Z, M, fast, p[:len(pm)], mask) - A.rho(Z, M, fast, p[len(pm):2 * len(pm)], mask))
        d, null = A.d_rho(Z, M, fast, pm, draws, mask), np.array(null)
        rows.append(dict(baselines=baselines, organ_donors=len(od), post_mortem=len(pm), pairs=int(mask.sum()), D_rho=d,
                         null_sd=null.std(ddof=1), null_q95=np.quantile(null, 0.95), p_labels=(1 + (null >= d).sum()) / (1 + len(null))))
    out = pd.DataFrame(rows)
    out.to_csv(HERE.parents[1] / "output" / "order_a317.csv", index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
