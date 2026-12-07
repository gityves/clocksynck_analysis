"""A470 shared helpers: paths, the friction log and a timed compass call.

Every example script calls `run(name, *args, **kwargs)`, which runs `cs.compass` with the A470 defaults (fast mode,
seed 0), writes its tables to `output/<name>/` and appends its wall time to `output/timing.csv`. Friction points go to
`output/friction.csv` through `friction(example, stage, kind, note)`.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "output"
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))

import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402

OUT.mkdir(exist_ok=True)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def friction(example: str, stage: str, kind: str, note: str) -> None:
    """Append one friction point (kind: missing option, unclear message, slow stage, confusing output, error)."""
    f = OUT / "friction.csv"
    row = pd.DataFrame([dict(example=example, stage=stage, kind=kind, note=note)])
    row.to_csv(f, mode="a", header=not f.exists(), index=False)
    log(f"FRICTION [{example} / {stage} / {kind}] {note}")


def run(name: str, data, *args, n_jobs: int = 4, **kw) -> cs.compass:
    """`cs.compass` with the A470 defaults; tables in output/<name>/, summary printed and saved."""
    kw.setdefault("mode", "fast")
    kw.setdefault("seed", 0)
    out = OUT / name
    t0 = time.time()
    log(f"compass {name}: start")
    res = cs.compass(data, *args, n_jobs=n_jobs, out_dir=out, **kw)
    dt = time.time() - t0
    s = res.summary()
    (out / "summary.txt").write_text(s)
    print(s, flush=True)
    f = OUT / "timing.csv"
    pd.DataFrame([dict(name=name, seconds=round(dt), n_jobs=n_jobs)]).to_csv(f, mode="a", header=not f.exists(),
                                                                          index=False)
    log(f"compass {name}: done in {dt / 60:.1f} min")
    return res
