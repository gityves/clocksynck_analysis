"""A596 (registered in paper/docs/registered_experiments.md): is the weaker clock-to-output link of lung fibrosis (A582, A591) there in
series not read before? After `a582.py score --set fibrosis [--axes 10]`.

    python a596.py      # ../output/pooled.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from a582 import OUT as A582  # noqa: E402
from third import pooled  # noqa: E402

OUT = HERE.parents[1] / "output"


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    pd.set_option("display.width", 260, "display.max_columns", 60, "display.max_colwidth", 50)
    for tag in ("", "_axes10"):
        T = pd.read_csv(A582 / f"contrasts_fibrosis{tag}.csv")
        comp = dict(np.load(A582 / f"companions_fibrosis{tag}.npz").items())
        for prog in ("shared", "tissue"):
            P = T[(T.programme == prog) & T.readable]
            for label, q in (("no known overlap (primary)", P[P["pool"]]), ("all new series", P)):
                if len(q) > 1:
                    rows.append(dict(reading=tag[1:] or "as measured", programme=prog, set=label, **pooled(q, comp, prog)))
        print(T[["name", "programme", "n_case", "n_control", "readable", "why", "align_pooled", "companion_q95", "rel_control", "rel_case", "gain_ratio", "gain_lo", "gain_hi", "shift_h", "p_change", "p_change_companion"]].round(2).to_string(index=False))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "pooled.csv", index=False)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
