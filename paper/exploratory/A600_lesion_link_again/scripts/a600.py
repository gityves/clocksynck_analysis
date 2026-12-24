"""A600 (registered in paper/docs/registered_experiments.md): in new pairs of lesion and uninvolved skin, do the outputs of the lesion follow the person's
time less? Clock of the uninvolved skin as instrument, code and settings of A582's second follow-up (`pairs_instrument.py`).

    python a600.py [--jobs 8]      # ../output/{a600,a600_cohorts}.csv
"""
import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import pandas as pd  # noqa: E402
import pairs_instrument as I  # noqa: E402

OUT = HERE.parents[1] / "output"
SHARED = HERE.parents[2] / "A597_own_outputs/output/shared_samples.csv"
CLASSES = ("psoriasis", "atopic dermatitis")


def main(a):
    OUT.mkdir(exist_ok=True)
    I.A._P.update(I.A.programmes())
    pairs = [c for c in I.K.new_cohorts(I.ROOT, shared=SHARED) if c["design"] == "pairs" and c["cls"] in CLASSES]
    I._T.extend((c, p, k) for k in (10, 0) for p in ("shared", "tissue") for c in pairs)
    with Pool(a.jobs) as pl:
        R = [r for r in pl.map(I.cohort, range(len(I._T)), chunksize=1) if r]
    rows, each = [], []
    for k in (10, 0):
        for p in ("shared", "tissue"):
            S = [r for r in R if r["axes"] == k and r["programme"] == p]
            each += [dict(name=r["name"], cls=r["cls"], programme=p, axes=k, n=r["n"], **{x: v for x, v in I.pool([r]).items() if x not in ("cohorts", "persons")}) for r in S]
            for label in ("both", *CLASSES):
                g = [r for r in S if label in ("both", r["cls"])]
                if g:
                    rows.append(dict(set=label, programme=p, axes=k, **I.pool(g)))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "a600.csv", index=False)
    pd.DataFrame(each).to_csv(OUT / "a600_cohorts.csv", index=False)
    pd.set_option("display.width", 230, "display.max_columns", 40)
    print(T[["set", "programme", "axes", "cohorts", "persons", "lesion_uninvolved_corr", "R_uninvolved", "R_lesion", "R_ratio", "R_ratio_lo", "R_ratio_hi", "p_companion", "gain_ratio", "gain_ratio_lo", "gain_ratio_hi", "clock_variance_ratio"]].round(3).to_string(index=False))
    print(pd.DataFrame(each)[["name", "programme", "axes", "n", "R_uninvolved", "R_lesion", "R_ratio", "gain_ratio"]].round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    main(ap.parse_args())
