"""A463b B3 depth rule (post hoc helper, 2026-12-05): median pseudobulk depth per A440 compartment (BRCA, COAD, ESCA, OV), aggregates
only; A440 frames rebuilt, no fit. Run from A401_cancer_timekeeping/scripts."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A401_cancer_timekeeping" / "scripts"))
sys.path.insert(0, str(HERE.parents[2]))
import a440_sc as M
OUTD = Path(__file__).resolve().parents[1] / "output" / "stageB" / "B3" / "depth_scratch"; M.OUT = OUTD
rows = []
def one(c, t, args):
    G = t["G"]
    for k, g in G.groupby("compartment"):
        rows.append(dict(cancer=c, compartment=k, n=len(g), median_depth=float(g.depth.median())))
    import pandas as pd
    pd.DataFrame(rows).to_csv(OUTD.parent / "a440_depth.csv", index=False)
    print(pd.DataFrame(rows).tail(len(G.compartment.unique())).to_string(), flush=True)
    return []
M.one_cancer = one
sys.argv = ["x", "--jobs", "2", "--only", "BRCA", "COAD", "ESCA", "OV"]
M.main()
