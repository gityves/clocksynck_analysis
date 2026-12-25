"""A612, descriptive: the catalogue of daily genes (`atlas.py` writes it). In how many organs is a gene daily, does it peak at one hour in all of them,
which are the clearest genes that organs share and that are an organ's own.

    python catalogue.py       # ../output/{organs_per_gene,common_genes,own_genes,daily_genes}.csv; daily_genes: every daily gene of every organ
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import clock_outputs as C  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT, W24 = HERE.parents[1] / "output", 2 * np.pi / 24


def main(group="sudden"):
    A = pd.read_parquet(DATA / "a612_cache/catalogue.parquet")
    A = A[A.group == group]
    A["kind"] = np.where(A.gene.isin(C.CLOCK_GENES), "clock", np.where(A.gene.isin(C.CLOCK_LIKE), "clock-like", np.where(A.gene.isin(C.EXCLUDED), "responsive", "output")))
    A = A.assign(z=A["size"] * np.exp(1j * A.hour * W24), daily=A.q < .05)
    # one line per gene and organ: the tissue where it is clearest
    B = A.sort_values("p").drop_duplicates(["gene", "organ"])
    n_org = B.organ.nunique()
    D = B[B.daily]
    g = D.groupby("gene").agg(organs=("organ", "nunique"), size=("size", "median"), mean=("z", lambda v: np.mean(v / np.abs(v))), kind=("kind", "first"))
    g["one_hour"], g["hour"] = np.abs(g["mean"]), np.angle(g["mean"]) / W24 % 24
    g["measured_in"] = B.groupby("gene").organ.nunique().reindex(g.index)
    g = g.drop(columns="mean")
    q = g[g.kind == "output"]
    bins = pd.cut(q.organs, [0, 1, 3, 6, 10, n_org], labels=["1", "2-3", "4-6", "7-10", f"11-{n_org}"])
    t = q.groupby(bins, observed=False).agg(genes=("organs", "size"), median_size=("size", "median"), same_hour=("one_hour", "median"))
    t["within_3h_of_the_mean"] = [np.nan if not len(i) else float(np.mean(np.abs(np.angle(np.exp(1j * (d.hour - g.hour.reindex(d.gene).to_numpy()) * W24))) < 3 * W24)) for i in (q.index[bins == b] for b in t.index) for d in [D[D.gene.isin(i)]]]
    t.to_csv(OUT / "organs_per_gene.csv")
    top = q.sort_values(["organs", "one_hour"], ascending=False)
    top.to_csv(OUT / "common_genes.csv")
    own = []
    for o, d in D[D.kind == "output"].groupby("organ"):
        k = d[d.gene.map(g.organs) == 1].sort_values("p").head(25)
        own.append(k[["organ", "tissue", "gene", "size", "hour", "p", "q"]].assign(others_measuring=B[B.gene.isin(k.gene)].groupby("gene").organ.nunique().reindex(k.gene).to_numpy() - 1))
    pd.concat(own).to_csv(OUT / "own_genes.csv", index=False)
    D.assign(organs=D.gene.map(g.organs)).sort_values(["organ", "q"])[["organ", "tissue", "gene", "kind", "hour", "size", "q", "organs"]].to_csv(OUT / "daily_genes.csv", index=False)
    pd.set_option("display.width", 200)
    print("daily in at least one organ:", len(q), "outputs of", B[B.kind == "output"].gene.nunique(), "measured;", n_org, "organs")
    print(t.round(2).to_string())
    print(top.head(30).round(2).to_string())
    print(D[D.kind == "output"].groupby("organ").size().sort_values(ascending=False).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
