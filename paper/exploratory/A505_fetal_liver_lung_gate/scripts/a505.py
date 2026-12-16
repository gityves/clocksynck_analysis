"""A505: stage-2 gate on the two clock-shaped fetal organs of the pooled E2b design (liver, lung); heart-kidney beside.

The A478 e2b_fetal stage-1 table (captured as in A502) is restricted to an organ pair; the gate (`Dataset.gate`), its
detection bound (`stages.bound`, compass gate-bound settings) and the shared-state iota are computed per pair. The
four-organ gate is recomputed first and must equal A478.

    python a505.py   -> output/gate.csv, output/bound_rates.csv
"""
from __future__ import annotations

import importlib
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from clocksync import stages as G
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

K = importlib.import_module("clocksync.compass")  # the module (clocksync.compass is also the function)
HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP / "A502_fetal_likelihood" / "scripts"))
import a502  # noqa: E402

OUT = HERE.parent / "output"
SAMPLING = "around the clock"
GATE_PERM, BOUND_REP, BOUND_PERM, IOTA_BOOT = 1000, 50, 200, 200
PAIRS = {"liver_lung": ["liver", "lung"], "heart_kidney": ["heart", "kidney"]}


def dataset(t: pd.DataFrame, organs, wf) -> Dataset:
    sub = t[t.compartment.isin(organs)].rename(columns={"resection": "donor"})
    return Dataset(sub, anchors=list(organs), waveform=wf)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore", category=UserWarning)
    t, wf = a502.capture("e2b_fetal")
    g4 = dataset(t, ["heart", "kidney", "liver", "lung"], wf).gate(n_perm=GATE_PERM, seed=0)
    ok = np.isclose(g4.p_pairing, 0.000999, atol=5e-6) and np.isclose(g4.p_acrophase, 0.00799, atol=5e-6)
    print(f"capture check: four-organ gate pairing p {g4.p_pairing:.6f}, acrophase p {g4.p_acrophase:.6f} -> "
          f"{'equal to A478' if ok else 'DIFFERENT'}", flush=True)
    if not ok:
        raise SystemExit("four-organ gate differs from A478; nothing scored")
    rows, rates = [], []
    for name, organs in PAIRS.items():
        ds = dataset(t, organs, wf)
        g = ds.gate(n_perm=GATE_PERM, seed=0)
        io = G.iota(ds.data, organs, SAMPLING, n_boot=IOTA_BOOT, seed=0)
        det = lambda tab: K._gate_passes(tab, organs, None, wf, BOUND_PERM, 0)
        b = G.bound(det, ds.table, wf, SAMPLING, BOUND_REP, seed=0)
        rows.append(dict(pair=name, n_donors=g.n_donors, n_pairs=g.n_pairs, p_pairing=g.p_pairing,
                         p_acrophase=g.p_acrophase, passes=bool(g.passes), pairing_z=g.pairing_z,
                         clock_share=g.clock_share, share_null_mean=g.share_null_mean, iota=io["iota"],
                         iota_lo=io.get("iota_lo"), iota_hi=io["iota_hi"], iota_clock=io["expected_clock"],
                         iota_verdict=io["verdict"], bound=b["bound"]))
        rates += [dict(pair=name, size=s, rate=r, n=b["n"][s]) for s, r in b["rates"].items()]
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT / "gate.csv", index=False)
    pd.DataFrame(rates).to_csv(OUT / "bound_rates.csv", index=False)
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    limit_threads(4)
    main()
