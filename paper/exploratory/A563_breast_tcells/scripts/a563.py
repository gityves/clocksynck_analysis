"""A563: do the T cells of a second breast atlas (Reed) carry the clock-shaped pattern of the first (Kumar), beyond gene sets and leaking RNA?

Statistic, gene sets and leaking tables of A562, for one atlas. T = CD4 and CD8 T cells of a donor, >= 20 cells.

    python a563.py check | score [--jobs 12]      # check: donors, shares and the first atlas only
Output (../output/): first_atlas.csv | tests.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A562_tcell_pattern/scripts")]
import a562 as B  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import cli, data  # noqa: E402
from common.paths import DATA  # noqa: E402

A, OUT = B.A, HERE.parents[1] / "output"
CORE = A.W.drop(["PER1", "PER2", "NR1D1"])


def leaking_share(cells, others, genes):
    """Upper bound of the share of every donor's T-cell counts that comes from its other compartments (A562)."""
    counts, expected = cells[genes].to_numpy(float), cells.depth.to_numpy(float)[:, None] * others
    usable = np.flatnonzero(0.01 * expected.sum(0) >= 5)
    lowest = usable[np.argsort(counts[:, usable].sum(0) / expected[:, usable].sum(0))[:B.LOWEST]]
    have = expected[:, lowest].sum(1)
    share = np.divide(counts[:, lowest].sum(1), have, out=np.zeros(len(cells)), where=have > 0)
    return np.clip(np.where(have >= 20, share, np.median(share[have >= 20])), 0, 1)


def second_atlas(kind):
    tissue = B.genome_table("breast_hbca_genome")[0]
    cells = pd.read_parquet(DATA / "breast_hbca_cells/tcells.parquet")
    cells = cells[(cells.compartment == kind) & (cells.n_cells >= 20)].rename(
        columns=lambda c: c if c in ("donor", "compartment", "n_cells", "depth") else canonical(c))
    cells = cells.loc[:, ~cells.columns.duplicated()].reset_index(drop=True)
    cells["donor"] = "breast_hbca:" + cells.donor.astype(str)
    cells = cells[cells.donor.isin(tissue.donor)].reset_index(drop=True)
    genes = [g for g in B.gene_columns(tissue) if g in cells.columns]
    pooled = tissue.groupby("donor")[genes + ["depth"]].sum().loc[cells.donor]
    others = pooled[genes].to_numpy(float) / pooled.depth.to_numpy(float)[:, None]
    cells = pd.concat([cells[["donor", "compartment", "n_cells", "depth"]], cells[genes]], axis=1).assign(stratum="reed")
    share = leaking_share(cells, others, genes)
    return cells, others[:, [genes.index(g) for g in A.CLOCK]], share


def main():
    parser = cli.parser(__doc__)
    parser.add_argument("stage", choices=("check", "score"))
    a = parser.parse_args()
    cli.setup(a)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "check":
        pb, _ = data.load("organ_breast")
        pb = pb[pb.compartment.isin(["breast:CD4_T", "breast:CD8_T"])].groupby(["donor", "stratum"])[[*A.CLOCK, "depth"]].sum().reset_index()
        rows = [dict(genes=n, donors=len(pb), **likelihood_test(pb, w, 2000, np.random.default_rng(563))) for n, w in (("all", A.W), ("core", CORE))]
        pd.DataFrame(rows).to_csv(OUT / "first_atlas.csv", index=False)
        print("first atlas, all T cells\n", pd.DataFrame(rows).round(4).to_string())
        cells, _, share = second_atlas("T")
        print("second atlas: donors", len(cells), "genes", cells.shape[1] - 5, "leaking share median", np.median(share).round(4), "max", share.max().round(3))
        return
    run, rows = Parallel(n_jobs=a.jobs), []
    for kind in ("T", "CD4_T", "CD8_T"):
        cells, others, share = second_atlas(kind)
        value = likelihood_test(cells, A.W, 5000, np.random.default_rng([563, 1]))
        core = likelihood_test(cells, CORE, 5000, np.random.default_rng([563, 2]))
        row = dict(kind=kind, donors=len(cells), LR=value["LR"], p_gene=value["p_gene"], p_shape=value["p_shape"], p=value["p"], core_p=core["p"])
        sets, missing, note = B.draw(cells, A.W, 200, 563)
        for family, waves in sets.items():
            lr = np.array(run(delayed(B.ratio)(cells[["donor", "stratum", "depth", *dict.fromkeys(w.genes)]], w) for w in waves))
            row |= {f"{family}_q95": np.quantile(lr, 0.95), f"{family}_share_above": np.mean(lr >= value["LR"])}
        lr = np.array(run(delayed(B.leaking)(cells, others, share, [563, 3, i]) for i in range(1000)))
        rows.append(row | dict(leaking_q95=np.quantile(lr, 0.95), p_leaking=(1 + np.sum(lr >= value["LR"])) / 1001, note=str(missing) + note))
    pd.DataFrame(rows).to_csv(OUT / "tests.csv", index=False)
    print(pd.DataFrame(rows).round(4).T.to_string())


if __name__ == "__main__":
    main()
