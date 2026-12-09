"""A475 Part 3: why do matched gene-set contrasts fail on GTEx (A470 E5 obesity: 5 of 20)? For each set of the E5
obesity design (unmatched labels, A470 anchors), record whether the contrast raised (and what) or returned a
collapsed host, and in which compartments. Aggregates only (set index, compartment names, counts).

    python diag_gene_set_failures.py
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
from clocksync.config import limit_threads  # noqa: E402

C = importlib.import_module("clocksync.compass")
limit_threads(1)


def main():
    import e_gtex as E
    from common import gtex
    sys.path.insert(0, str(E.PAPER / "exploratory/ledger_gaps/scripts"))
    t15, _ = E.tissues15()
    mod = E.MODULES["obese"]
    pb, don = gtex.load(tissues=sorted(set(t15) | set(mod)), hardy=(0, 1, 2), genes="all", depth="library_size",
                        require_tod=False)
    don["cohort"] = np.where(don.hardy == 0, "vent", "fast")
    don["status"] = E.labels("obese").reindex(don.index).map({1.0: "case", 0.0: "control"})
    don = don[don.status.notna()]
    pb = pb[pb.donor.isin(don.index)].copy()
    pb["stratum"] = pb.donor.map(don.cohort)
    wf = cs.waveform.gtex()
    sets, _ = C._gene_sets(pb, wf, 20, 0)
    keep = set(wf.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
    gcols = set(C._gene_columns(pb))
    pb = pb[[c for c in pb.columns if c in keep or c not in gcols]]
    pb = pb.astype(dict.fromkeys([c for c in pb.columns if c in gcols], np.float64))
    anc = [t for t in t15 if t in set(pb.compartment) and t != "Whole Blood"]
    lab = don.status.astype(str)
    lab.index = lab.index.astype(str)
    levels = ("control", "case")
    def one(i, w):
        try:
            d = cs.Dataset(pb, anchors=anc, donors=don, waveform=w, mixed_strata=True)
            c = d.contrast(lab, levels=levels, targets=list(d.compartments), n_perm=10, n_boot=0, host_prior="arm",
                           permutation=C.PERMUTATION)
            t = c.table
            z2 = t[[f"z2_{g}" for g in levels]].astype(float)
            V = t[[f"V_{g}" for g in levels]].astype(float)
            bad = list(t.index[(z2 > C.COLLAPSED_Z2).any(axis=1) | (V <= 0).any(axis=1)])
            return dict(kind="matched", set=i, outcome="collapsed" if bad else "ok", compartments="; ".join(bad),
                        max_z2=float(np.nanmax(z2.to_numpy())), min_V=float(np.nanmin(V.to_numpy())))
        except Exception as e:  # noqa: BLE001  (diagnostic: record every failure type)
            return dict(kind="matched", set=i, outcome=f"raised {type(e).__name__}", compartments=str(e)[:160])

    from joblib import Parallel, delayed
    rows = Parallel(n_jobs=4)(delayed(one)(i, w) for i, w in enumerate(sets["matched"]))
    out = pd.DataFrame(rows)
    out.to_csv(HERE.parent / "output/diag_gene_set_failures.csv", index=False)
    print(out.groupby(["kind", "outcome"]).size())


if __name__ == "__main__":
    main()
