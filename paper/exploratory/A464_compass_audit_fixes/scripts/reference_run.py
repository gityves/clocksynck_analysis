"""A464 stage A check: one small compass run (fast mode, reduced counts) whose tables are compared before and after
the stage-A code changes (failure rule, warnings, structure, speed cuts must leave every value unchanged).

    python reference_run.py --tag before|after [--jobs 1]   ->  output/reference_<tag>/<table>.csv
    python reference_run.py --compare before after          ->  max relative difference per table and column
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
sys.path[:0] = [str(HERE.parents[1] / "compass_2026-12-03" / "audit")]

TABLES = ("pattern", "reading", "comparison", "body", "exposure", "flags")


def run(tag: str, jobs: int) -> None:
    from clocksync.config import limit_threads
    limit_threads()
    import importlib
    C = importlib.import_module("clocksync.compass")
    from common import big
    C.SETTINGS["fast"].update(gene_sets=6, gene_set_perm=10, perm=100, boot=30, gate_perm=100, l1_perm=100,
                              bound_rep=5, bound_perm=50, fit_boot=20, iota_boot=50, bracket=2, bracket_perm=50,
                              rho_perm=20, drop_boot=20, halvings=6, contamination_rep=2)
    t, d = big(n_donors=80, n_comp=10, n_genes=1100, seed=3)
    d["age"] = np.random.default_rng(5).uniform(20, 80, len(d))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = C.compass(t, "donor", "compartment", donors=d, anchors=["fibroblast", "endothelial cell", "pericyte"],
                      groups="status", levels=("control", "case"), exposure="age", sampling="hospital hours",
                      seed=0, n_jobs=jobs, verbose=True)
    out = OUT / f"reference_{tag}"
    out.mkdir(parents=True, exist_ok=True)
    for name in TABLES:
        x = getattr(r, name)
        if x is not None:
            x.to_csv(out / f"{name}.csv")
    pd.Series({k: str(v) for k, v in (r.arrangement or {}).items()}).to_csv(out / "arrangement.csv")
    pd.Series({k: str(v) for k, v in r.shared["gate"].to_series().items()} |
              {f"gs_{k}": str(v) for k, v in (r.shared.get("gene_sets") or {}).items()}).to_csv(out / "shared.csv")
    (out / "summary.txt").write_text(r.summary())


def compare(a: str, b: str) -> None:
    for f in sorted((OUT / f"reference_{a}").glob("*.csv")):
        g = OUT / f"reference_{b}" / f.name
        if not g.exists():
            print(f"{f.name}: missing in {b}")
            continue
        x, y = pd.read_csv(f, index_col=0), pd.read_csv(g, index_col=0)
        common = [c for c in x.columns if c in y.columns]
        worst = []
        for c in common:
            u, v = pd.to_numeric(x[c], errors="coerce"), pd.to_numeric(y[c].reindex(x.index), errors="coerce")
            if u.notna().any() and x[c].dtype != bool:
                d = (u - v).abs() / np.maximum(1e-12, u.abs())
                d = d[np.isfinite(d)]
                if len(d) and d.max() > 1e-10:
                    worst.append(f"{c} {d.max():.2g}")
            elif not x[c].astype(str).equals(y[c].reindex(x.index).astype(str)):
                worst.append(f"{c} (text)")
        extra = sorted(set(x.columns) ^ set(y.columns))
        print(f"{f.name}: {'identical' if not worst else '; '.join(worst)}" + (f"  [columns only in one: {extra}]"
                                                                              if extra else ""))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--compare", nargs=2)
    a = ap.parse_args()
    compare(*a.compare) if a.compare else run(a.tag, a.jobs)
