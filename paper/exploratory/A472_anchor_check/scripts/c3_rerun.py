"""A472: the A470 C3 run (GTEx fast deaths 08-18 h, anchors "auto") rerun after the organ-name fix of
`anchors.resolve` (bulk organs before cell-type patterns; "\\bglia", "\\bastro"), scored with the A470 C3 criterion
(circular r of offsets vs A123 truth (i) >= 0.895). Outputs in output/c3_working_hours/ and output/c3_rerun.csv.

    python c3_rerun.py [--jobs 3]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A470_compass_port_check/scripts"))
import _inputs  # noqa: E402

OUT = HERE.parent / "output"
_inputs.OUT = OUT  # compass tables, timing in A472's output

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    from clocksync.config import limit_threads
    limit_threads(1)
    import e_gtex
    e_gtex.c3(a.jobs)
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
                             hi=np.nanquantile(b, .975), agrees=r >= 0.895,
                             median_abs_offset_err_h=te.offset_err_h.abs().median(),
                             log2_amp_r=np.corrcoef(te.log2_amp, te.log2_amp_true)[0, 1])])
    out.to_csv(OUT / "c3_rerun.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
