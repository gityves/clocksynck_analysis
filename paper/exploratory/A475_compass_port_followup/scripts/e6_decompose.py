"""A475 Part 1, E6: where does compass's D_rho (+0.81) differ from A317's (0.621)? On the A470 E6 table (12 body
tissues; organ donors, ventilated post-mortem, fast as baseline), D_rho is recomputed with compass's own estimator
(`compass._d_rho`, anchor-free pair phases, Fisher-Lee) switching one factor at a time: the reliability
disattenuation added in A464 (H464.3), and the number of draws of the larger arm (compass 5, A317 20). Rule
(registered): a factor explains the difference when removing it brings D_rho within 0.10 of 0.621. Aggregates only.

    python e6_decompose.py
"""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "exploratory/A470_compass_port_check/scripts"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync import pairwise as PW  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

C = importlib.import_module("clocksync.compass")
limit_threads(4)
OLD = 0.621


def main():
    import e_gtex as E
    _, body = E.tissues15()
    pb, don = E.cohort(body)
    don = don[don.group.notna()]
    wf = cs.waveform.gtex()
    t = pb[pb.donor.isin(don.index)][["donor", "compartment", "depth"] + list(wf.genes)].copy()
    t["donor"] = t.donor.astype(str)
    lab = don.group.astype(str)
    lab.index = lab.index.astype(str)
    arms = [lab.index[lab == g].to_numpy() for g in ("ventilated", "organ donor")]
    base = lab.index[lab == "fast"].to_numpy()
    z = PW.states(t, wf)
    rows = []
    for name, draws, disatt in (("compass (5 draws, disattenuated)", C.RHO_DRAWS, True),
                                ("5 draws, not disattenuated", C.RHO_DRAWS, False),
                                ("20 draws (A317), disattenuated", 20, True),
                                ("20 draws (A317), not disattenuated", 20, False)):
        rng = np.random.default_rng([0, 317])  # compass's seed for the observed D_rho
        pb_ = C._phases(z, t, base)
        rb = C._reliability(z, t, base, C.REL_HALVINGS, rng) if disatt else 1.0
        d, r = C._d_rho(z, t, arms, pb_, rng, draws, rb, C.REL_HALVINGS if disatt else 0)
        rows.append(dict(variant=name, D_rho=d, rho_ventilated=r[0], rho_organ_donor=r[1], rel_baseline=rb,
                         n_pairs=int(pb_.notna().sum()), within_0_10_of_old=abs(d - OLD) <= 0.10))
        print(rows[-1], flush=True)
    rng = np.random.default_rng([0, 317])
    n = min(len(a) for a in arms)
    rel = {g: C._reliability(z, t, rng.choice(a, n, replace=False) if len(a) > n else a, C.REL_HALVINGS, rng)
           for g, a in zip(("ventilated", "organ donor"), arms)}
    out = pd.DataFrame(rows)
    out.attrs["arm_reliability"] = rel
    out.to_csv(HERE.parent / "output/e6_decompose.csv", index=False)
    print(out.to_string(), "\narm reliabilities at n", n, rel)


if __name__ == "__main__":
    main()
