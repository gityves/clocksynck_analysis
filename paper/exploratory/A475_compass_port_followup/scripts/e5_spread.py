"""A475 Part 1, E5 obesity "reordered" (iii): the reference arm's pair-phase spread (circular SD of the anchor-free
pair phases over the compartment pairs, compass's `ref_spread_h`) on the clock genes against the same spread on the 20
matched gene sets of the run (CLAUDE.md pair-phase rule: random gene sets give pair phases near 0, so organs sharing
one phase cannot show an order beyond them). Reference = the A470 E5 obesity control arm (all controls with RIN, before
matching; compass reads the matched arm, a post hoc simplification noted in the report). Aggregates only.

    python e5_spread.py
"""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A470_compass_port_check/scripts"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync import pairwise as PW  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

C = importlib.import_module("clocksync.compass")
limit_threads(4)


def spread(t, w, donors):
    ph = C._phases(PW.states(t, w), t, donors).dropna().to_numpy()
    return float(np.sqrt(-2 * np.log(abs(np.mean(np.exp(1j * ph / C.HOURS)))))) * C.HOURS, len(ph)


def main():
    import e_gtex as E
    from common import gtex
    t15, _ = E.tissues15()
    mod = E.MODULES["obese"]
    pb, don = gtex.load(tissues=sorted(set(t15) | set(mod)), hardy=(0, 1, 2), genes="all", depth="library_size",
                        require_tod=False)
    don["status"] = E.labels("obese").reindex(don.index).map({1.0: "case", 0.0: "control"})
    don = don[don.status.notna()]
    pb = pb[pb.donor.isin(don.index)].copy()
    pb["donor"] = pb.donor.astype(str)
    cohort = pd.Series(np.where(don.hardy == 0, "vent", "fast"), index=don.index.astype(str))
    pb["stratum"] = pb.donor.map(cohort)
    wf = cs.waveform.gtex()
    sets, _ = C._gene_sets(pb, wf, 20, 0)
    ctrl = don.index[don.status == "control"].astype(str).to_numpy()
    rows = [dict(set="clock", **dict(zip(("spread_h", "n_pairs"), spread(pb, wf, ctrl))))]
    for i, w in enumerate(sets["matched"]):
        rows.append(dict(set=f"matched {i}", **dict(zip(("spread_h", "n_pairs"), spread(pb, w, ctrl)))))
    out = pd.DataFrame(rows)
    m = out[out.set != "clock"].spread_h
    summ = pd.DataFrame([dict(set="summary", spread_h=float(out.spread_h.iloc[0]), matched_median=float(m.median()),
                              matched_q95=float(np.quantile(m, 0.95)), above_q95=bool(out.spread_h.iloc[0] >
                                                                                     np.quantile(m, 0.95)))])
    pd.concat([out, summ], ignore_index=True).to_csv(HERE.parent / "output/e5_obese_spread.csv", index=False)
    print(pd.concat([out, summ], ignore_index=True).to_string())


if __name__ == "__main__":
    main()
