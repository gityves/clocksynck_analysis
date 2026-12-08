"""A474 H474.1 fail branch: does the A472 check flag the learned host of every target that moves (B2 Tabula Sapiens;
B3 targets with a sign change beyond the pooled SE)? Same checks as compass (`b_regression.checked`).
Output: output/b_fail_branch.csv."""
import sys
from pathlib import Path

import pandas as pd

sys.argv = sys.argv[:1]
import b_regression as B  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "output"
MOVING = ["tabula_sapiens", "ADNC_seaad_dlpfc", "ADNC_seaad_mtg", "AD_seaad_mtg", "DLBpure_mssm", "age_hbcc",
          "age_mssm", "lung_ipf_hlca"]


def one(name):
    S = B._setup()
    b1 = pd.read_csv(OUT / "b1_anchors.csv").set_index("target")
    learned = b1.loc[name, "learned"].split(";")
    kept, notes = B.checked(S.Target(name), learned)
    return dict(target=name, learned=";".join(learned), learned_after_check=";".join(kept), flagged=bool(notes),
                notes=notes, cns=bool(b1.loc[name, "cns"]))


if __name__ == "__main__":
    from joblib import Parallel, delayed
    t = pd.DataFrame(Parallel(n_jobs=8, batch_size=1)(delayed(one)(n) for n in MOVING))
    t.to_csv(OUT / "b_fail_branch.csv", index=False)
    print(t[["target", "cns", "flagged", "notes"]].to_string(index=False))
