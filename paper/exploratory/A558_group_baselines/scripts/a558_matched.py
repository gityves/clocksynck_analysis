"""A558, second extension: the matched GTEx contrasts (A164, A208, A231, A233, A235, A546) and the liver knockout (A111 H111.3) with one
baseline per true group.

The registered scripts run unmodified (same matching, seeds, draws, pooling and tests); only two things differ. (1) clocksync is the copy
~/.cache/a558/own: `Dataset.contrast` gives every true group, and the donors outside the comparison, a baseline of their own
(`patches/own_baselines.patch`; the host was already fitted on the donors of the comparison only). (2) When case labels are swapped within
matched sets, the baseline follows the true label, not the swapped one (`perm_chunk` below).

    PYTHONPATH=~/.cache/a558/own/src python a558_matched.py <a164|a208|a231|a233|a235|a546|a111> [--conditions ...] [--jobs 4]
    PYTHONPATH=~/.cache/a558/after/src python a558_matched.py check     # today's package without the correction = the registered values?

Outputs: output/matched/<analysis>/ (aggregates only).
"""
import argparse
import copy
import importlib
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT, EXPLORATORY, PAPER = HERE.parent / "output/matched", HERE.parents[1], HERE.parents[2]
FOLDERS = dict(a164="A164_gtex_metabolic_matched", a208="A208_sex_coupling", a231="A231_age_coupling", a233="A233_chronic_conditions",
               a235="A235_metabolic_offset")
for folder in [*FOLDERS.values(), "A546_obesity_coupling", "ledger_gaps", "A111_feeding_controls"]:
    sys.path.insert(0, str(EXPLORATORY / folder / "scripts"))
sys.path[:0] = [str(HERE), str(PAPER)]

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402

CORRECTED = hasattr(cs.Dataset, "_with_own_baselines")


def true_baselines(dataset, plan: dict, tissue: str):
    """The dataset for swapped labels of one tissue: baselines follow the true labels of the matched sets."""
    import compute_a164 as A
    new = copy.copy(dataset)
    new.true_groups = A.labels(plan[tissue])
    return new


def _chunk(statistic, dataset, plan, seeds):
    """`perm_chunk` of A164 / A208 (same donor keys, same draws) on `true_baselines`."""
    import compute_a164 as A
    from clocksync.config import limit_threads
    limit_threads(1)
    donors = sorted({d for sets in plan.values() for members in sets for d in members})
    of_tissue, out = {t: true_baselines(dataset, plan, t) for t in plan}, []
    for seed in seeds:
        key = dict(zip(donors, np.random.default_rng(seed).random(len(donors))))
        out.append([statistic(of_tissue[t], A.labels(plan[t], key=key), t) for t in plan])
    return np.array(out)


def perm_chunk_164(dataset, plan, seeds):
    import compute_a164 as A
    return _chunk(A.dstar, dataset, plan, seeds)


def perm_chunk_208(dataset, plan, seeds):
    import compute_a208 as B
    return _chunk(B.stat2, dataset, plan, seeds)


def run(analysis: str, jobs: int, conditions) -> None:
    import a558_matched as functions  # by reference, so that worker processes find them
    import compute_a164 as A
    import compute_a208 as B
    A.perm_chunk, B.perm_chunk = functions.perm_chunk_164, functions.perm_chunk_208
    out = OUT / (analysis if not conditions else f"{analysis}_{'_'.join(conditions)}")
    out.mkdir(parents=True, exist_ok=True)
    if analysis == "a111":
        return knockout().to_csv(out / "knockout.csv", index=False)
    if analysis == "a546":
        import a546
        a546.OUT = out
        return a546.run("score", jobs)
    module = importlib.import_module(f"compute_{analysis}")
    module.OUT = out
    options = ["--jobs", str(jobs)] + ([] if analysis == "a164" else ["--stage", "score"])
    module.main(options + (["--conditions", *conditions] if conditions else []))


def knockout() -> pd.DataFrame:
    """H111.3 as registered: liver on the WAT + lung host, ad libitum, BLKO against Alb-Cre, labels permuted within the hour of sampling."""
    import _common as C
    from common import data
    table, donors = data.load("manella2021")
    genes = C.gene_qc(table, "manella2021")
    waveform = C.waveform_without(sorted(genes[~genes.kept].gene.unique()))
    fed = table[table.donor.isin(donors.index[donors.feeding == "AL"])]
    dataset = cs.Dataset(fed, anchors=["WAT", "Lung"], donors=donors, waveform=waveform)
    result = dataset.contrast("genotype", levels=("AlbCre", "BLKO"), targets=["Liver"], blocks="zt", n_perm=1000, n_boot=200, seed=0)
    row = result.table.loc["Liver"].to_dict()
    row["p_less_d_star"] = cs.stats.perm_p(result.null["d_star"]["Liver"], result.observed["d_star"]["Liver"], "less")
    return pd.DataFrame([row | dict(corrected=CORRECTED)])


def check() -> None:
    """Observed d* per tissue with today's package and no correction, against the registered tables."""
    import compute_a231 as age
    import compute_a233 as conditions
    import matched_label as M
    cohorts, rows = M.load_cohorts(), []
    for name, design, registered in (("copd", conditions.design_of("copd"), "A233_chronic_conditions"),
                                     ("htn", conditions.design_of("htn"), "A233_chronic_conditions")):
        plans, datasets, *_ = M.build(design, cohorts)
        _, now = M.observed(datasets, plans)
        then = pd.read_csv(EXPLORATORY / registered / "output/score_tissues.csv")
        then = then[then.design == name].set_index(["cohort", "tissue"]).d_star
        difference = (now.set_index(["cohort", "tissue"]).d_star - then).abs()
        rows.append(dict(design=name, tissues=len(difference), matched=int(difference.notna().sum()), largest_difference=difference.max()))
    before = knockout().iloc[0]
    rows.append(dict(design="liver knockout", tissues=1, matched=1, largest_difference=abs(before.d_star + 0.287)))
    table = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT / "check.csv", index=False)
    print(table.to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("analysis", choices=[*FOLDERS, "a546", "a111", "check"])
    parser.add_argument("--conditions", nargs="*")
    parser.add_argument("--jobs", type=int, default=4)
    a = parser.parse_args()
    warnings.simplefilter("ignore")
    if (a.analysis == "check") == CORRECTED:
        raise SystemExit(f"wrong copy of clocksync for {a.analysis!r}: {cs.__file__}")
    check() if a.analysis == "check" else run(a.analysis, a.jobs, a.conditions)
