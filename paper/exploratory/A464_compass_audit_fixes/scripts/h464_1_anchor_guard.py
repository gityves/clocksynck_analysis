"""A464 H464.1: anchor-stability guard (`clocksync.compass._anchor_guard`) on synthetic cohorts.

Design (as `audit/check_anchor_leak.py`): 60 + 60 donors, both arms around the clock (0-24 h), gene noise 0.35 on the
clock genes (`with_genome=False`), five organs at -2 ... +2 h (ORGANS5), depth 2e6. Two anchor sets: 3 (fibroblast,
endothelial cell, pericyte) and 4 (+ smooth muscle cell). The host's reference anchor is the anchor with most donors,
ties: the first listed (fibroblast). Scenarios on the case arm:
    null            nothing
    ref_shift3      fibroblast (reference anchor) 3 h later      ref_quiet05     fibroblast amplitude x 0.5
    nonref_shift3   pericyte 3 h later                           nonref_quiet05  pericyte amplitude x 0.5
    organ_shift2    organ1 2 h later, anchors unchanged          organ_quiet06   organ3 amplitude x 0.6, anchors unchanged
Per cohort: the contrast as compass runs it (aligned permutations, arm prior), the unguarded table, the guard, and the
kept reading (guard's contrast when it has one, else the unguarded one). Offset and volume calls per organ, both readings.

    python h464_1_anchor_guard.py --reps 30 --perm 300 --jobs 4     ->  output/h464_1/{draws.csv, rates.csv, summary.txt}
    python h464_1_anchor_guard.py --smoke
"""

import argparse
import importlib
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "h464_1"
sys.path[:0] = [str(HERE.parents[1] / "compass_2026-12-03" / "audit")]

from common import ANCHORS, ORGANS5, arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402

C = importlib.import_module("clocksync.compass")
LEVELS = ("control", "case")
TAU = 0.35
AX = ("offset", "volume")
ANCHOR_SETS = {3: list(ANCHORS), 4: [*ANCHORS, "smooth muscle cell"]}
ORGANS = [k for k in ORGANS5 if k.startswith("organ")]
SCEN = {"null": {}, "ref_shift3": {"fibroblast": dict(shift_h=3.0)}, "ref_quiet05": {"fibroblast": dict(amp=0.5)},
        "nonref_shift3": {"pericyte": dict(shift_h=3.0)}, "nonref_quiet05": {"pericyte": dict(amp=0.5)},
        "organ_shift2": {"organ1": dict(shift_h=2.0)}, "organ_quiet06": {"organ3": dict(amp=0.6)}}
MOVED = {"ref_shift3": "fibroblast", "ref_quiet05": "fibroblast", "nonref_shift3": "pericyte",
         "nonref_quiet05": "pericyte"}
PLANTED = {"organ_shift2": ("organ1", "offset"), "organ_quiet06": ("organ3", "volume")}


def called(tab, k, ax):
    return bool(k in tab.index and str(tab.loc[k].get(f"call_{ax}", "")) in ("up", "down"))


def one(n_anchor, scen, seed, perm):
    limit_threads(1)
    anchors = ANCHOR_SETS[n_anchor]
    base = dict(ORGANS5)
    if n_anchor == 4:
        base["smooth muscle cell"] = (0.85, 0.0, 0.08)
    base = {**{a: base[a] for a in anchors}, **{k: base[k] for k in ORGANS}}  # anchors first: fibroblast = reference
    t, donors = arms(base, {"case": SCEN[scen]}, seed=seed, tau=TAU, with_genome=False)
    lab = donors.status
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = Dataset(t, anchors=anchors, donors=donors)
        targets = ds.compartments
        c = C._contrast(ds, lab, LEVELS, targets, [], perm, 0, seed)
        row = dict(anchors=n_anchor, scenario=scen, seed=seed)
        if c.observed is None:
            return dict(row, gate="arm gate failed")
        raw = C._classify(c, [], C.MARGINS, LEVELS, None, False, set())
        g = C._anchor_guard(c, ds, t, donors, lab, LEVELS, targets, [], dict(perm=perm, boot=0), seed)
        kept_c = g["contrast"] if g["contrast"] is not None else c
        kept = C._classify(kept_c, [], C.MARGINS, LEVELS, None, False, set()) if g["contrast"] is not None else raw
        rest = [a for a in anchors if a != g["dropped"]]
        try:
            ac = C._anchor_calls(kept_c, rest)
            rest_called = bool(any(v < C.ALPHA for v in ac.values()))
        except Exception:
            rest_called = False
    row.update(gate="ok", fired=bool(g["called"]), called_anchors=";".join(g["called"]),
               dropped=g["dropped"] or "", verdict=g["verdict"], rest_anchor_called=rest_called,
               kept_is_reread=g["contrast"] is not None)
    for k in ORGANS:
        for ax in AX:
            row[f"{k}_{ax}_raw"] = called(raw, k, ax)
            row[f"{k}_{ax}_kept"] = called(kept, k, ax)
    return row


def evaluate(d):
    """rates.csv: one row per (anchors, scenario)."""
    d = d[d.gate == "ok"]
    rows = []
    for (na, sc), x in d.groupby(["anchors", "scenario"]):
        r = dict(anchors=na, scenario=sc, n=len(x), fire_rate=float(x.fired.mean()))
        fx = x[x.fired]
        if sc in MOVED:
            r["moved_is_dropped"] = float((fx.dropped == MOVED[sc]).mean()) if len(fx) else np.nan
        r["n_fired"] = len(fx)
        r["rest_anchor_called"] = float(x.rest_anchor_called.mean()) if na == 4 else np.nan
        pk, pa = PLANTED.get(sc, (None, None))
        for ax in AX:
            for rd in ("raw", "kept"):
                cols = [f"{k}_{ax}_{rd}" for k in ORGANS if k != pk]
                r[f"organ_{ax}_{rd}"] = float(x[cols].to_numpy(float).mean())  # false-call rate, unplanted organs
        if pk:
            for rd in ("raw", "kept"):
                r[f"power_{rd}"] = float(x[f"{pk}_{pa}_{rd}"].mean())
        rows.append(r)
    return pd.DataFrame(rows)


def summary(rt):
    L = ["H464.1 pass rules (A464), evaluated on rates.csv", ""]
    ok = True

    def line(name, passed, detail):
        nonlocal ok
        ok &= bool(passed)
        L.append(f"({name}) {'PASS' if passed else 'FAIL'}: {detail}")

    ms = rt[rt.scenario.isin(MOVED)]
    worst = ms[["organ_offset_kept", "organ_volume_kept"]].max(axis=1)
    line("a", (worst <= 0.05).all(), "organ offset and volume call rates in the kept reading <= 0.05 in every anchor "
         "scenario; max per cell: " + "; ".join(f"{a}/{s} {w:.3f}" for a, s, w in zip(ms.anchors, ms.scenario, worst)))
    rs = rt[rt.scenario.isin(["ref_shift3", "ref_quiet05"])]
    line("b", (rs.moved_is_dropped >= 0.80).all(), "moved anchor is the dropped one in >= 0.80 of fired cohorts "
         "(reference shift and halving); " + "; ".join(f"{a}/{s} {v:.2f} (of {n})" for a, s, v, n in
                                                     zip(rs.anchors, rs.scenario, rs.moved_is_dropped, rs.n_fired)))
    nl = rt[rt.scenario == "null"]
    line("c", (nl.fire_rate <= 0.10).all(), "null: guard fires in <= 0.10; " + "; ".join(
        f"{a} anchors {v:.3f}" for a, v in zip(nl.anchors, nl.fire_rate)))
    ps = rt[rt.scenario.isin(PLANTED)]
    gap = ps.power_raw - ps.power_kept
    line("d", (gap <= 0.05).all(), "organ-power cells: power kept within 0.05 of unguarded (unguarded - kept); " +
         "; ".join(f"{a}/{s} {r:.2f} vs {k:.2f}" for a, s, r, k in zip(ps.anchors, ps.scenario, ps.power_raw,
                                                                         ps.power_kept)))
    L += ["", f"All pass: {ok}. Fallback if not: flag and wording only."]
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--perm", type=int, default=300)
    ap.add_argument("--smoke", action="store_true", help="one cohort per cell, 50 permutations, to a smoke folder")
    ap.add_argument("--scen", nargs="*", default=list(SCEN))
    ap.add_argument("--anchors", nargs="*", type=int, default=[3, 4])
    a = ap.parse_args()
    if a.smoke:
        a.reps, a.perm = 1, 50
    out = OUT / "smoke" if a.smoke else OUT
    out.mkdir(parents=True, exist_ok=True)
    cells = [(na, s, r) for na in a.anchors for s in a.scen for r in range(a.reps)]
    rows = []
    for i in range(0, len(cells), 20):  # partial results every 20 cohorts
        for r in Parallel(n_jobs=a.jobs, return_as="generator")(
                delayed(one)(na, s, r, a.perm) for na, s, r in cells[i:i + 20]):
            rows.append(r)
            print(f"done {len(rows)}/{len(cells)} anchors={r['anchors']} {r['scenario']} seed={r['seed']} "
                  f"{r.get('verdict', r.get('gate'))}", flush=True)
        pd.DataFrame(rows).to_csv(out / "draws.csv", index=False)
    d = pd.DataFrame(rows)
    rt = evaluate(d)
    rt.to_csv(out / "rates.csv", index=False)
    txt = summary(rt) if {"null", "ref_shift3", "ref_quiet05", "nonref_shift3", "nonref_quiet05", "organ_shift2",
                          "organ_quiet06"} <= set(rt.scenario) and set(rt.anchors) == {3, 4} else \
        "(partial scenario set: pass rules not evaluated)"
    (out / "summary.txt").write_text(txt + "\n")
    print(rt.to_string(index=False))
    print(txt)


if __name__ == "__main__":
    main()
