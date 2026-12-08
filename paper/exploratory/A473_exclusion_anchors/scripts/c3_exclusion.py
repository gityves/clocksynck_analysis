"""A473 descriptive: the A470 C3 run (GTEx fast deaths 08-18 h) with anchors from the organ exclusion rule
(`anchors.exclusion`: CNS, blood/immune organs, cultured cells, tumours excluded), scored as A470 C3.
Outputs: output/c3_working_hours/ (compass tables) and output/c3_exclusion.csv.

    python c3_exclusion.py [--jobs 6]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A470_compass_port_check/scripts"))
import _inputs  # noqa: E402

OUT = HERE.parent / "output"
_inputs.OUT = OUT
_run = _inputs.run


def run_exclusion(name, data, *args, **kw):
    from clocksync import anchors as A
    anc, rule, tab = A.exclusion(sorted(data.compartment.unique()))
    _inputs.log(f"{rule}; excluded {list(tab.index[tab.excluded])}")
    kw["anchors"] = anc
    return _run(name, data, *args, **kw)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    from clocksync.config import limit_threads
    limit_threads(1)
    import e_gtex
    e_gtex.run = run_exclusion
    e_gtex.c3(a.jobs)
    import numpy as np
    import pandas as pd
    from common.benchmark import evaluate as ev
    rd = pd.read_csv(OUT / "c3_working_hours/reading.csv", index_col=0)
    anc = pd.read_csv(OUT / "c3_working_hours/anchors.csv", index_col=0)
    truth = pd.read_csv(HERE.parents[1] / "A123_working_hours/output/truth_i.csv", index_col=0)
    te = ev.tissue_errors(pd.DataFrame({"amplitude": rd.rel_amplitude, "offset_h": rd.offset_h}), truth)
    r = ev.circ_corr(te.offset_h, te.offset_h_true)
    rng = np.random.default_rng(0)
    b = [ev.circ_corr(te.offset_h.to_numpy()[i], te.offset_h_true.to_numpy()[i])
         for i in (rng.integers(0, len(te), len(te)) for _ in range(1000))]
    out = pd.DataFrame([dict(tissues=len(te), anchors=int(anc.anchor.sum()), r=r, lo=np.nanquantile(b, .025),
                             hi=np.nanquantile(b, .975), median_abs_offset_err_h=te.offset_err_h.abs().median(),
                             log2_amp_r=np.corrcoef(te.log2_amp, te.log2_amp_true)[0, 1])])
    out.to_csv(OUT / "c3_exclusion.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
