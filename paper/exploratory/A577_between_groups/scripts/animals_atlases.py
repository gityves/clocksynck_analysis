"""A577, second follow-up (descriptive): both pattern conditions in sheep and mouse organs and in the cell-type atlases.

    RUN_CAP_GB=60 paper/common/run.sh paper/exploratory/A577_between_groups/scripts/animals_atlases.py --jobs 8
Output: output/animals_atlases.csv (one row per source and compartment).
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parents[3]), str(EXP / "A561_lymphocyte_limit/scripts"), str(EXP / "A562_tcell_pattern/scripts"), str(EXP / "celltype_organ_atlas/scripts")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync._core import arms  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT, WF, KEYS, MIN = HERE.parents[1] / "output", cs.gtex(), ["donor", "compartment", "depth", "stratum", "n_cells"], 15
CLOCK, MORNING = list(WF.genes), np.mod(np.asarray(WF.psi) * arms.HOURS, 24) < arms.MORNING_BEFORE


def sources():
    from common import data
    from common.paths import DATA
    yield "sheep", pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet")
    yield "mouse", pd.read_parquet(EXP / "A394_mouse_organisation/output/mouse_genomewide.parquet")
    for o in ("lung", "kidney", "liver", "heart", "colon"):  # rows as `table` of a429.py, which needs an older clocksync
        pb = pd.read_parquet(DATA / f"cells/a429_celltype_map/pseudobulk_{o}.parquet").drop(columns="role")
        pb = pb[pb.groupby("compartment").donor.transform("nunique") >= 10]
        yield f"fine cell types: {o}", pb[pb.groupby("donor").compartment.transform("size") >= 2].reset_index(drop=True)
    import a561
    import a562
    for name in a561.FIBROBLASTS:
        clock, donors = data.load(name)
        if "healthy" in donors:
            clock = clock[clock.donor.isin(donors.index[donors.healthy.astype(bool)])]
        pb = a562.genome_table(f"{name}_genome")[0].drop(columns="stratum")
        yield f"atlas: {name}", clock[["donor", "compartment", "stratum"]].merge(pb, on=["donor", "compartment"], how="inner", validate="1:1")


def unit(source, name, t, seed):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rng, strata = np.random.default_rng([5771, seed]), t.stratum.nunique() if "stratum" in t else 1
    row = dict(source=source, compartment=name, samples=len(t), strata=strata)
    try:
        lr = likelihood_test(t, WF, 999, rng)
    except ValueError:
        return row | dict(label="not read")
    row |= dict(p_gene=lr["p_gene"], p_shape=lr["p_shape"], pattern=lr["p"] < 0.05)
    offset = arms.sample_offset(t, WF, [c for c in t.columns if c not in KEYS and pd.api.types.is_numeric_dtype(t[c])])
    if not row["pattern"]:
        return row | dict(label="no pattern")
    if offset is None:
        return row | dict(label="not read")
    a = arms.arms_test(t, WF, offset, 199, rng)
    row |= {k: a[k] for k in ("T", "p_rival", "p_unlinked", "p_tolerant")} | dict(label=a["arms"])
    if a["arms"] == "not read":
        return row
    evening = [g for g, m in zip(CLOCK, MORNING) if not m]
    codes, false = pd.factorize(t.stratum)[0] if "stratum" in t else np.zeros(len(t), int), 0
    scale = np.exp(offset) * t.depth.to_numpy(float)
    for _ in range(10):  # evening genes of other samples, rescaled to this sample's depth and offset
        q, order = t[["depth", *(["stratum"] if "stratum" in t else []), *CLOCK]].copy(), np.arange(len(t))
        for c in np.unique(codes):
            i = np.flatnonzero(codes == c)
            order[i] = rng.permutation(i)
        q[evening] = t[evening].to_numpy(float)[order] * (scale / scale[order])[:, None]
        false += arms.arms_test(q, WF, offset, 99, rng)["arms"] == arms.CLOCK_FITS
    return row | dict(control_clock=false / 10)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    jobs, rows = ap.parse_args().jobs, []
    for s, (source, pb) in enumerate(sources()):
        pb = pb.loc[:, ~pb.columns.duplicated()]
        tasks = [(source, str(k), t.reset_index(drop=True), 1000 * s + i) for i, (k, t) in enumerate(pb.groupby("compartment", sort=True, observed=True)) if len(t) >= MIN]
        got = Parallel(jobs)(delayed(unit)(*x) for x in tasks)
        rows += got
        print(source, pb.shape, pd.Series([r["label"] for r in got]).value_counts().to_dict(), flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "animals_atlases.csv", index=False)
    print(pd.crosstab(d.source, d.label).to_string(), "\ncontrol", d.groupby("source").control_clock.mean().round(3).to_dict())
    print(d[d.label != "clock"].round(3).to_string())
