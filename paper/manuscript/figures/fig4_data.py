"""Aggregates drawn in Figure 4: leave-one-gene-out phase rings of fetal organs and of the same organs in adults.

Fetal samples: public, adjusted as in the scored analyses (`fetal_samples.unit`). Adults: GTEx sudden deaths, bulk tissue
(controlled access: only the smoothed profiles are written, every grid point averages an effective number of at least
8 donors). Every gene is read against the phase of the other 13 genes. Illustration of scored analyses (A243, A328, A242,
A244), not a statistic. Output: data/fig4_rings.csv (unit, gene, peak_h, bin_h, z, n).

    python fig4_data.py
"""
import sys

import numpy as np
import pandas as pd

from _common import DATA, PAPER
import rings
from fetal_samples import unit

sys.path.insert(0, str(PAPER))
from common import gtex as G  # noqa: E402

FETAL = ["adrenal_blind", "adrenal_all", "cortex", "medulla", "lung", "liver", "heart", "kidney"]
ADULT = {"adrenal": "Adrenal Gland", "lung": "Lung", "liver": "Liver", "heart": "Heart - Left Ventricle",
         "kidney": "Kidney - Cortex"}
BINS, KERNEL = 24, 3.0


def rows(name, y, genes, strata, min_n):
    z, order, peak = rings.leave_one_out(y, genes, strata=strata, n_bins=BINS, min_n=min_n, kernel_h=KERNEL)
    return [dict(unit=name, gene=g, peak_h=p, bin_h=(b + 0.5) * 24 / BINS, z=z[i, b], n=len(y))
            for i, (g, p) in enumerate(zip(order, peak)) for b in range(BINS)]


def main():
    out = []
    for name in FETAL:
        y, obs = unit(name)
        out += rows(name, y.to_numpy(float), list(y.columns), obs.block.to_numpy(), 3)
        print(name, len(y), flush=True)
    pb, donors = G.load(tissues=list(ADULT.values()), hardy=(0, 1, 2, 3, 4), require_tod=False)
    fast = donors.index[donors.hardy.isin((1, 2))]
    genes = [c for c in pb.columns if c not in ("donor", "compartment", "depth")]
    for name, tissue in ADULT.items():
        t = pb[(pb.compartment == tissue)]
        f = t[t.donor.isin(fast)]
        use, label = (f, "sudden deaths") if len(f) >= 60 else (t, "all deaths")
        strata = donors.hardy.reindex(use.donor).to_numpy()
        out += rows(f"adult_{name}", rings.log_fractions(use, genes), genes, strata, 8)
        print("adult", name, len(use), label, flush=True)
    DATA.mkdir(exist_ok=True)
    pd.DataFrame(out).to_csv(DATA / "fig4_rings.csv", index=False)


if __name__ == "__main__":
    main()
