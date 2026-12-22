"""A558: compass before and after "every group has its own baseline", on every design that compares two groups.

The designs, options and seeds are those of A479 (disease scan), A478 (GTEx) and A554; only clocksync differs. The version is the one on
PYTHONPATH: the tag `before-group-baselines` (--version before) or the fix (--version after); the script checks which one it got.

    PYTHONPATH=<clocksync>/src python a558.py run --version before|after --designs <name ...> [--jobs 4]
    python a558.py size                 # difference in mean expression between the groups, per compartment
    python a558.py report               # calls lost and gained, couplings, the registered test: output/*.csv

Outputs: output/<version>/<design>/ (`Compass.to_dir`). GTEx: aggregates only (no per-donor table is written).
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT, EXPLORATORY, PAPER = HERE.parent / "output", HERE.parents[1], HERE.parents[2]
for folder in ("A479_disease_scan", "A478_full_rerun", "A475_compass_port_followup", "A470_compass_port_check", "A554_slow_deaths"):
    sys.path.insert(0, str(EXPLORATORY / folder / "scripts"))
sys.path.insert(0, str(PAPER))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import binom  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync import groups as group_module  # noqa: E402

DISEASE = ["crohn_inflamed", "crohn_uninflamed", "crohn_all", "ia_crohn", "taurus_groups", "gse266616", "heart_dcm", "heart_dcm_healthy",
           "heart_myocarditis", "masld_d2", "ckd_kpmp", "islets_t2d", "endometriosis", "lung_hlca_fibrotic", "lung_natri_ild", "skin_ad",
           "skin_ad_nonlesional"]
CONDITIONS = ["t2d", "copd", "depression", "htn", "ihd", "obese", "smoking"]
GTEX = ["intensive_care", *(f"gtex_{c}" for c in CONDITIONS), "brain_death", "age", "slow_deaths"]
CHANGES = ("up", "down", "changed")
AXES = ("coupling", "volume", "noise", "offset")
FALSE_CALL = 0.10  # registered: chance of >= 1 gained call in a run without any change (compartments 0.05, body 0.05)


class Captured(Exception):
    """The arguments of a compass call."""


def design(name: str) -> tuple:
    """(data, options) of the registered call of a design."""
    if name in DISEASE:
        import scan
        options = scan.DESIGNS[name]() | scan.REGISTERED.get(name, {})
        return options.pop("data"), options

    def capture(_, data, *args, **options):
        raise Captured(data, options)
    import e_gtex
    import p_gtex
    p_gtex.run = e_gtex.run = capture
    try:
        if name == "slow_deaths":
            import a554
            a554.cs = type("Capture", (), dict(compass=staticmethod(lambda data, **options: capture(None, data, **options))))
            a554.compass(1)
        elif name == "intensive_care":
            p_gtex.e1(1)
        elif name == "brain_death":
            e_gtex.e6(1)
        elif name == "age":
            p_gtex.age(1)
        else:
            p_gtex.e5(1, name.removeprefix("gtex_"), "named")
    except Captured as call:
        data, options = call.args
    return data, {k: v for k, v in options.items() if k not in ("mode", "seed", "n_jobs", "out_dir", "verbose", "per_donor")}


def run(version: str, names: list, jobs: int, mode: str) -> None:
    after = hasattr(group_module, "with_group_baselines")
    if after != (version == "after"):
        raise SystemExit(f"clocksync at {cs.__file__} is not the version {version!r}")
    for name in names:
        started = time.time()
        data, options = design(name)
        folder = OUT / (version if mode == "paper" else f"{version}_{mode}") / name
        print(time.strftime("%H:%M:%S"), version, name, sorted(options), flush=True)
        result = cs.compass(data, mode=mode, seed=0, n_jobs=jobs, out_dir=folder, **options)
        print(result, f"\n{name}: {(time.time() - started) / 60:.1f} min", flush=True)


def size() -> None:
    """SD over the clock genes of the group difference in mean log fraction, sampling error removed, strata adjusted."""
    genes, rows = list(cs.gtex().genes), []
    for name in DISEASE + GTEX:
        table, options = design(name)
        table = table.rename(columns={"resection": "donor"})
        labels = options["groups"]
        labels = options["donors"][labels] if isinstance(labels, str) else pd.Series(labels)
        case = table.donor.map(labels).astype(str)
        table = table[case.isin(options["levels"])]
        stratum = options.get("stratum") or "stratum"
        for k, x in table.groupby("compartment"):
            a = (case[x.index] == options["levels"][1]).to_numpy(float)
            strata = pd.get_dummies(x[stratum].astype(str) if stratum in x else pd.Series("", index=x.index)).to_numpy(float)
            design_matrix = np.column_stack([strata, a])
            if min(a.sum(), (1 - a).sum()) < 8 or np.linalg.matrix_rank(design_matrix) < design_matrix.shape[1]:
                continue
            y = np.log((x[genes].to_numpy(float) + 0.5) / x.depth.to_numpy(float)[:, None])
            inverse = np.linalg.inv(design_matrix.T @ design_matrix)
            fitted = inverse @ design_matrix.T @ y
            error = ((y - design_matrix @ fitted)**2).sum(0) / (len(x) - design_matrix.shape[1]) * inverse[-1, -1]
            rows.append(dict(design=name, compartment=k, donors=len(x), sd=np.sqrt(max(fitted[-1].var(ddof=1) - error.mean(), 0))))
    pd.DataFrame(rows).to_csv(OUT / "size.csv", index=False)


def calls(version: str, name: str) -> tuple[dict, dict]:
    """((where, axis) -> call code, facts) of a saved run; where: a compartment or "body"."""
    result = cs.Compass.load(OUT / version / name)
    table, out = result.details.comparison, {}
    if table is not None and "call_volume" in table:
        out = {(k, axis): table.loc[k, f"call_{axis}"] for k in table.index[table.status == "ok"] for axis in AXES}
    if result.body is not None and "call" in result.body:
        out |= {("body", statistic): code for statistic, code in result.body.call.items()}
    reading = result.details.reading
    facts = dict(gate=result.shared["gate"].passes, estimable=bool(out),
                 coupling=np.nan if reading is None else reading.coupling.median(),
                 detached="" if reading is None else ", ".join(reading.index[reading.detached.astype(bool)]))
    return out, facts


def report() -> None:
    rows, moved = [], []
    for name in [n for n in DISEASE + GTEX if all((OUT / v / n / "summary.txt").exists() for v in ("before", "after"))]:
        (old, a), (new, b) = calls("before", name), calls("after", name)
        for where in sorted(set(old) | set(new), key=str):
            before, after = old.get(where, "absent"), new.get(where, "absent")
            if before != after:
                kind = "gained" if after in CHANGES and before not in CHANGES else "lost" if before in CHANGES and after not in CHANGES else \
                    "reversed" if before in CHANGES and after in CHANGES else "other"
                moved.append(dict(design=name, where=where[0], axis=where[1], before=before, after=after, kind=kind))
        kinds = [m["kind"] for m in moved if m["design"] == name]
        rows.append(dict(design=name, **{f"{k}_before": v for k, v in a.items()}, **{f"{k}_after": v for k, v in b.items()},
                         calls_before=sum(c in CHANGES for c in old.values()), calls_after=sum(c in CHANGES for c in new.values()),
                         **{kind: kinds.count(kind) for kind in ("gained", "lost", "reversed")}))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "runs.csv", index=False)
    pd.DataFrame(moved).to_csv(OUT / "changes.csv", index=False)
    read = table[table.estimable_after]
    gained = int((read.gained > 0).sum())
    test = dict(runs=len(read), with_gained_call=gained, p=float(binom.sf(gained - 1, len(read), FALSE_CALL)),
                lost=int(table.lost.sum()), reversed=int(table.reversed.sum()))
    pd.Series(test).to_csv(OUT / "test.csv", header=False)
    print(table.to_string(), "\n", pd.DataFrame(moved).query("kind != 'other'").to_string(), "\n", test)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("run", "size", "report"))
    parser.add_argument("--version", choices=("before", "after"))
    parser.add_argument("--designs", nargs="+", default=DISEASE)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--mode", default="paper", choices=("paper", "fast"))
    a = parser.parse_args()
    warnings.simplefilter("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "run":
        from clocksync.config import limit_threads
        limit_threads(1)
        run(a.version, a.designs, a.jobs, a.mode)
    else:
        dict(size=size, report=report)[a.stage]()
