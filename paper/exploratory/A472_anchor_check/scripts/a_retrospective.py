"""A472 Part A retrospective: the per-anchor check (`clocksync.anchors.check`) on the A470 input tables of every run with
anchors (C1, C2, C3, E1, E2a x 9, E3 per cancer, E5 x 2, E6).

The A470 example scripts build each input table and call `_inputs.run`; here `run` is replaced by a capture that
keeps the table (clock-gene columns only) and runs the check against the anchors A470's compass used
(`A470 output/<name>/anchors.csv`, after its own stage-1 drop) with A470's stage-1 calls (`pattern.csv`).
Auto anchors (C3, E2a) would be dropped when they fail and >= 3 remain; given anchors are flagged only.
GTEx: only aggregates per anchor tissue are written (no donor row).

    python a_retrospective.py [--only c1 c2 c3 e1 e2a e3 e5 e6]
Outputs: output/a_check.csv (run, anchor, clock_shaped, partners, rotation_edges, median_z_rot, pairing_edges, fails,
reason, source, would_drop), output/a_runs.csv (per run: anchors, failing, would drop, rerun needed).
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
A470 = HERE.parents[1] / "A470_compass_port_check"
sys.path.insert(0, str(A470 / "scripts"))
import _inputs  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync import anchors as A  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from clocksync.waveform import mouse as mouse_waveform  # noqa: E402

OUT = HERE.parent / "output"
KEYS = ("donor", "compartment", "depth", "stratum", "n_cells")
ROWS, RUNS, PREV = [], [], []


def capture(name, data, *args, n_jobs=4, **kw):
    d = A470 / "output" / name
    if not (d / "anchors.csv").exists() or kw.get("anchors") is None:
        _inputs.log(f"{name}: no anchored A470 run, skipped")
        return None
    at = pd.read_csv(d / "anchors.csv", index_col=0)
    anc = list(at.index[at.anchor])
    pat = pd.read_csv(d / "pattern.csv", index_col=0).pattern.eq("clock-shaped")
    mouse = kw.get("species") == "mouse"
    wf = mouse_waveform() if mouse else cs.gtex()
    tab = data if mouse else data[[c for c in data.columns if c in KEYS or canonical(c) in wf.genes]]
    bad = [c for c in tab.columns if c not in KEYS and canonical(c) in wf.genes and not np.isfinite(tab[c]).all()]
    if bad:  # as compass: clock genes not measured in every sample leave the waveform
        wf = wf.drop([canonical(c) for c in bad])
        tab = tab.drop(columns=bad)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        c = A.check(tab, anc, wf, pattern=pat, n_perm=200, seed=0)
    auto = kw.get("anchors") == "auto"
    fail = list(c.index[c.fails])
    drop = auto and fail and len(anc) - len(fail) >= 3
    c = c.assign(run=name, source="auto" if auto else "given", would_drop=c.fails & bool(drop))
    ROWS.append(c.reset_index())
    RUNS.append(dict(run=name, source="auto" if auto else "given", n_anchors=len(anc), failing=";".join(fail),
                     would_drop=";".join(fail) if drop else "", rerun_needed=bool(drop)))
    _inputs.log(f"{name}: {len(anc)} anchors, failing {fail or 'none'}{' -> dropped' if drop else ''}")
    runs, rows = pd.DataFrame(RUNS), pd.concat(ROWS, ignore_index=True)
    if PREV:
        runs = pd.concat([PREV[0][~PREV[0].run.isin(runs.run)], runs], ignore_index=True)
        rows = pd.concat([PREV[1][~PREV[1].run.isin(rows.run)], rows], ignore_index=True)
    rows.to_csv(OUT / "a_check.csv", index=False)
    runs.to_csv(OUT / "a_runs.csv", index=False)
    return None


_inputs.run = capture
_inputs.friction = lambda *a, **k: None  # A470's friction log is not touched
import c_mouse  # noqa: E402
import e_cells  # noqa: E402

for m in (c_mouse, e_cells):
    m.run, m.friction = capture, _inputs.friction


def gtex_module():
    """Imported only when a GTEx step runs: its `_shared` (gtex_cues) shadows the atlas loader's (E2a)."""
    import e_gtex
    e_gtex.run, e_gtex.friction = capture, _inputs.friction
    return e_gtex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=["c1", "c2", "c3", "e1", "e2a", "e3", "e5", "e6"])
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    if (OUT / "a_runs.csv").exists():  # a partial rerun replaces only its own runs
        old_runs, old = pd.read_csv(OUT / "a_runs.csv"), pd.read_csv(OUT / "a_check.csv")
        PREV.extend([old_runs, old])
    steps = {"c1": lambda: c_mouse.c1(1), "c2": lambda: c_mouse.c2(1), "e2a": lambda: e_cells.e2a(1),
             "e3": lambda: e_cells.e3(1), "c3": lambda: gtex_module().c3(1), "e1": lambda: gtex_module().e1(1, timed=False),
             "e6": lambda: gtex_module().e6(1), "e5": lambda: [gtex_module().e5(1, c) for c in ("t2d", "obese")]}
    for k in a.only:
        try:
            steps[k]()
        except Exception as e:  # noqa: BLE001
            _inputs.log(f"{k}: {type(e).__name__}: {e}")
    r = pd.DataFrame(RUNS)
    print(r.to_string(index=False))


if __name__ == "__main__":
    main()
