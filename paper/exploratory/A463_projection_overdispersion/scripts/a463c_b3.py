"""A463c, B3 psi half under E1_cal: the A440 decomposition (`b_b3.py --part a440`) with V + kappa tau2_k L_k L_k', kappa
from the accepted calibration (output/A463c/b3cal/decision.csv), plus the registered reading.

    a463c_b3.py --part run [--jobs 3] [--check]      outputs: output/A463c/b3/B3/estimate[_check]/a440/decomposition.csv
    a463c_b3.py --part summary                       output/A463c/b3/summary.csv (E0 and E1_est from A463b stage B)

Registered reading (A463c): cancer-cell c_HIGH psi / fibroblast psi >= 1.5 in >= 3 of BRCA, COAD, ESCA, OV; BRCA and
COAD fibroblasts (1.9e6) below the validated depth: reported, not read.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "output" / "A463c" / "b3"
CAL = HERE.parent / "output" / "A463c" / "b3cal" / "decision.csv"
CANCERS, LOW_DEPTH = ("BRCA", "COAD", "ESCA", "OV"), ("BRCA", "COAD")


def run(args):
    import pandas as pd
    dec = pd.read_csv(CAL).iloc[0]
    if not bool(dec.accepted):
        raise SystemExit("calibration not accepted: E1_cal is not used (registered)")
    os.environ["A463C_KAPPA"] = str(float(dec.kappa))
    import b_common as B
    import b_b3
    B.STAGEB = OUT
    a = argparse.Namespace(extra_poisson="estimate", check=args.check, jobs=args.jobs, part="a440")
    b_b3.run_a440(a, B.setup(a, "B3"))


def summary():
    import pandas as pd
    stb = HERE.parent / "output" / "stageB" / "B3"
    rows = []
    for model, f in (("E0", stb / "none"), ("E1_est", stb / "estimate"), ("E1_cal", OUT / "B3" / "estimate")):
        d = pd.read_csv(f / "a440" / "decomposition.csv").set_index(["cancer", "compartment"])
        for c in CANCERS:
            h, fb = d.loc[(c, "cancer_cells_c_HIGH")], d.loc[(c, "fibroblasts")]
            rows.append(dict(model=model, cancer=c, psi_cancer=h.psi, psi_fibroblast=fb.psi, ratio=h.psi / fb.psi,
                             c_cancer=h.coupling, c_fibroblast=fb.coupling, S_cancer=h.S, S_fibroblast=fb.S,
                             depth_validated=c not in LOW_DEPTH))
    t = pd.DataFrame(rows)
    t["ratio_ge_1_5"] = t.ratio >= 1.5
    n = t.groupby("model").agg(n_ge=("ratio_ge_1_5", "sum"),
                               n_ge_validated=("ratio_ge_1_5", lambda x: int(x[t.loc[x.index, "depth_validated"]].sum())))
    n["passes"] = n.n_ge >= 3
    t.to_csv(OUT / "summary.csv", index=False)
    n.to_csv(OUT / "summary_reading.csv")
    print(t.round(3).to_string(index=False), "\n", n.to_string())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=("run", "summary"), required=True)
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    run(args) if args.part == "run" else summary()


if __name__ == "__main__":
    main()
