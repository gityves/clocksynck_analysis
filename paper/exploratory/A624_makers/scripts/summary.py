"""A624, tables from the scored files: who makes the daily genes of every tissue.

    python summary.py      # ../output/{makers_of_daily_genes,maker_share,daily_genes_by_maker}.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output"
FAR = np.log(5)                                                                        # bulk level this far above the map: the maker may be missing from the atlases


def main():
    g = pd.read_parquet(DATA / "a624_cache/genes_by_maker.parquet")
    g["daily"] = g.q < .05
    g["call"] = np.select([g.maker.isna(), g.above_map > FAR, g.share >= .8, g.share >= .5], ["not in the map", "maker may be missing", "one maker", "main maker"], "several makers")
    r = []
    for t, q in g.groupby("tissue"):
        d = q[q.daily]
        c = d.call.value_counts(normalize=True)
        r.append(dict(tissue=t, donors=int(q.donors.max()), genes=len(q), daily=len(d), **{k: round(float(c.get(k, 0)), 3) for k in ("one maker", "main maker", "several makers", "maker may be missing", "not in the map")},
                      own=int((d.own == True).sum()), agree=round(float((d.agree[d.atlases >= 2] == d.atlases[d.atlases >= 2]).mean()), 3)))      # noqa: E712
    r = pd.DataFrame(r).sort_values("daily", ascending=False)
    r.to_csv(OUT / "makers_of_daily_genes.csv", index=False)
    # share of the daily genes per maker against genes of the same level and p-value-free background
    s = []
    for t, q in g[g.maker.notna()].groupby("tissue"):
        own = q[q.own == True]                                                         # noqa: E712
        for k, v in own.groupby("maker"):
            if len(v) >= 10:
                s.append(dict(tissue=t, maker=k, own_genes=len(v), daily=int(v.daily.sum()), share_daily=float(v.daily.mean()), share_daily_all=float(q.daily.mean())))
    s = pd.DataFrame(s)
    s.to_csv(OUT / "maker_share.csv", index=False)
    d = g[g.daily].sort_values(["organ", "tissue", "q"])
    d[["gene", "tissue", "maker", "share", "second", "second_share", "times", "call", "own", "atlases", "agree", "hour", "size", "p", "q"]].round(4).to_csv(OUT / "daily_genes_by_maker.csv", index=False)
    pd.set_option("display.width", 220)
    print(r.to_string(index=False))
    print("all daily genes x tissue:", len(d), "| one maker", round((d.call == "one maker").mean(), 3), "| main maker", round((d.call == "main maker").mean(), 3), "| several", round((d.call == "several makers").mean(), 3), "| missing", round(d.call.isin(["maker may be missing", "not in the map"]).mean(), 3))


if __name__ == "__main__":
    main()
