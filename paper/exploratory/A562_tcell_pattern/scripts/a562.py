"""A562: is the weak clock-shaped pattern of tissue T cells (A561) specific to clock genes, and more than counts leaking from other cells?

Data, pairs and pooled statistic (sum of LR' over atlases) of A561, on the genome-wide tables.
  sets     the sum of LR' of companion gene sets (200 expression-matched, 200 responsive per atlas, set i of every atlas added up)
  leaking  1,000 tables without a T-cell clock: every clock gene's counts permuted between donors (within stratum, per gene), a share of each
           donor's counts replaced by the pooled profile of its other compartments. The share is an upper bound per donor: its T-cell counts
           over those expected from the other compartments, on the 20 genes where the T cells of the atlas have the lowest ratio.

    python a562.py check | score [--jobs 4]      # check: shares and set counts only, no LR'
Output (../output/): shares.csv, tests.csv, atlases.csv
"""
import sys
import warnings
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[3]), str(HERE.parents[2] / "A561_lymphocyte_limit/scripts")]
import a561 as A  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.compass.contamination import _of_the_others  # noqa: E402
from clocksync.compass.gene_sets import draw, gene_columns  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import cli, data  # noqa: E402

_spec = spec_from_file_location("gene_rhythms_shared", HERE.parents[3] / "results/figure_2/scripts/gene_rhythms/_shared.py")
_shared = module_from_spec(_spec)
_spec.loader.exec_module(_shared)
genome_table = _shared.genome_table

OUT, N_SETS, N_TABLES, SEED, LOWEST = HERE.parents[1] / "output", 200, 1000, 562, 20
GUT = ("organ_colon", "kong_ileum", "kong_colon", "ibd_ileum", "ibd_rectum")


def load(name):
    """(genome-wide rows of healthy donors, T rows, fraction of every gene in the donor's other compartments, share per T row)."""
    clock, donors = data.load(name)  # the rows and strata of A561
    if "healthy" in donors:
        clock = clock[clock.donor.isin(donors.index[donors.healthy.astype(bool)])]
    pb = genome_table(f"{name}_genome")[0].drop(columns="stratum")
    pb = clock[["donor", "compartment", "stratum"]].merge(pb, on=["donor", "compartment"], how="left", validate="1:1")
    difference = abs(pb[A.CLOCK].to_numpy(float).sum() / clock[A.CLOCK].to_numpy(float).sum() - 1)
    assert difference < (0.01 if name == "lung_hlca" else 1e-9), (name, difference)  # lung: two builds, 0.3 % of the counts apart
    genes = gene_columns(pb)
    rows = np.flatnonzero(pb.compartment == A.T_CELLS[name])
    counts, depth = pb[genes].to_numpy(np.float32), pb.depth.to_numpy(float)
    others = _of_the_others(counts, depth, pb.donor.astype(str).to_numpy(), pb.compartment.astype(str).to_numpy(), A.T_CELLS[name])
    known = np.isfinite(others).all(1)
    expected = depth[rows, None] * np.nan_to_num(others)
    usable = np.flatnonzero(0.01 * expected[known].sum(0) >= 5)
    lowest = usable[np.argsort(counts[rows][known][:, usable].sum(0) / expected[known][:, usable].sum(0))[:LOWEST]]
    with np.errstate(divide="ignore", invalid="ignore"):
        share = np.where(known, counts[rows][:, lowest].sum(1) / expected[:, lowest].sum(1), 0.0)
    enough = known & (expected[:, lowest].sum(1) >= 20)  # too few expected counts to measure a donor: the median of the atlas
    share = np.clip(np.where(enough, np.nan_to_num(share), np.median(share[enough])), 0, 1)
    clock = [genes.index(g) for g in A.CLOCK]
    return pb, pb.iloc[rows].reset_index(drop=True), np.nan_to_num(others[:, clock]), share


def ratio(table, waveform):
    limit_threads(1)
    warnings.simplefilter("ignore")
    try:
        return float(likelihood_test(table, waveform, 0, None)["LR"])
    except (ValueError, np.linalg.LinAlgError):
        return np.inf  # a set that cannot be read counts as reaching the clock


def leaking(cells, others, share, seed):
    """One table without a clock of the T cells' own."""
    rng, out = np.random.default_rng(seed), cells[["donor", "compartment", "stratum", "depth"]].copy()
    depth, x = cells.depth.to_numpy(float), cells[A.CLOCK].to_numpy(float) / cells.depth.to_numpy(float)[:, None]
    own = np.maximum(x - share[:, None] * others, 0)
    for rows in cells.groupby("stratum").indices.values():
        for g in range(own.shape[1]):
            own[rows, g] = own[rng.permutation(rows), g]
    out[A.CLOCK] = own * depth[:, None] + rng.poisson(share[:, None] * others * depth[:, None])
    return ratio(out, A.W)


def main():
    parser = cli.parser(__doc__)
    parser.add_argument("stage", choices=("check", "score"))
    a = parser.parse_args()
    cli.setup(a)
    OUT.mkdir(parents=True, exist_ok=True)
    units, shares = {}, []
    for j, name in enumerate(A.T_CELLS):
        pb, cells, others, share = load(name)
        sets, missing, note = draw(pb, A.W, N_SETS, SEED + j)
        needed = sorted({g for family in sets.values() for w in family for g in w.genes} | set(A.CLOCK))
        units[name] = (cells[["donor", "compartment", "stratum", "depth", *needed]], others, share, sets)
        leak = (share[:, None] * others * cells.depth.to_numpy(float)[:, None]).sum(1) / np.maximum(cells[A.CLOCK].sum(axis=1), 1)
        shares.append(dict(atlas=name, donors=len(cells), share_median=np.median(share), share_max=share.max(),
                           clock_counts_from_others=float(np.median(leak)), sets={k: len(v) for k, v in sets.items()}, note=str(missing) + note))
        print(shares[-1], flush=True)
    pd.DataFrame(shares).to_csv(OUT / "shares.csv", index=False)
    if a.stage == "check":
        return
    run = Parallel(n_jobs=a.jobs)
    observed, family, tables = {}, {"matched": {}, "responsive": {}}, {}
    for j, (name, (cells, others, share, sets)) in enumerate(units.items()):
        observed[name] = ratio(cells, A.W)
        for kind in family:
            family[kind][name] = np.array(run(delayed(ratio)(cells[["donor", "stratum", "depth", *dict.fromkeys(w.genes)]], w) for w in sets[kind]))
        tables[name] = np.array(run(delayed(leaking)(cells, others, share, [SEED, j, i]) for i in range(N_TABLES)))
        print(name, "done", flush=True)

    def judge(names):
        value = sum(observed[n] for n in names)
        out = dict(LR=value)
        for kind, sums in family.items():
            total = sum(sums[n] for n in names)
            out |= {f"{kind}_q95": float(np.quantile(total, 0.95)), f"{kind}_share_above": float(np.mean(total >= value))}
        total = sum(tables[n] for n in names)
        return out | dict(leaking_q95=float(np.quantile(total, 0.95)), p_leaking=float((1 + np.sum(total >= value)) / (1 + N_TABLES)))

    groups = {"all nine": list(units), "outside the gut": [n for n in units if n not in GUT], "gut": [n for n in units if n in GUT]}
    pd.DataFrame([dict(atlases=k, **judge(v)) for k, v in groups.items()]).to_csv(OUT / "tests.csv", index=False)
    pd.DataFrame([dict(atlas=n, **judge([n])) for n in units]).to_csv(OUT / "atlases.csv", index=False)
    print(pd.read_csv(OUT / "tests.csv").round(3).to_string(), "\n", pd.read_csv(OUT / "atlases.csv").round(3).to_string())


if __name__ == "__main__":
    main()
