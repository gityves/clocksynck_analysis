"""A510: what the switch of compass stage 1 from signed C to the offset-corrected likelihood ratio LR' changes on the A478 data.

Each A478 loader is run unchanged through `A478_full_rerun/scripts/rerun.py` with its `run` replaced, as A502 did: the
call of `compass._pattern_stage` is intercepted (paper mode, seed 0), so the stage-1 table, waveform, gene sets,
settings and the initial anchors are exactly those compass uses, and nothing after stage 1 is computed. In the
interception, compass's own stage 1 is run (LR', core loop, gene-set companions; detection bounds and iota skipped),
then the anchor drop and the A472 anchor check of `compass` are emulated, with the C pattern (A478 pattern.csv: must
reproduce A478 anchors.csv) and with the LR' pattern; `compass._detached` is applied to the A478 reading with both.

    python a510.py <rerun row> [rerun args]        e.g.  python a510.py e3  |  python a510.py e5 --cond obese --jobs 1
    python a510.py summary                          -> output/{flips.csv,anchor_changes.csv,detached_changes.csv,
                                                              runs.csv,checks.csv}
    A510_BASE=<A479 output> A510_OUT=<folder> python a510.py a479 <design> [--caliper 0.2]   (A511 part B: the A479
                                                              scan designs, compared with their own output folder)
Outputs per run: output/<name>/stage1.csv, output/<name>/meta.json. Nothing here writes to A478 output/.
"""
from __future__ import annotations

import importlib
import json
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from clocksync import stages as G
from clocksync.config import limit_threads

K = importlib.import_module("clocksync.compass")  # the module (clocksync.compass is also the function)

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
OUT = Path(os.environ.get("A510_OUT", HERE.parent / "output"))
A478 = Path(os.environ.get("A510_BASE", EXP / "A478_full_rerun" / "output"))  # the run folders compared with (A511: A479)
sys.path.insert(0, str(EXP / "A478_full_rerun" / "scripts"))
import rerun as R  # noqa: E402

ALPHA = K.ALPHA
FORCE = "--force" in sys.argv


class _Captured(BaseException):
    pass


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def emulate_anchors(anc: list, anchors, include, clock: pd.Series, t, wf, st, seed) -> tuple[list, list, list]:
    """compass's anchor drop (stage-1 failures, kept when fewer than 3 would remain) and the A472 check (anchors
    sharing no rotation edge dropped), as in `compass._compass_run`. `clock`: compartment -> clock-shaped.
    Returns (final anchors, dropped by stage 1, dropped by the rotation check)."""
    anc = list(anc)
    dropped1, dropped2 = [], []
    failing = [a for a in anc if not bool(clock.get(a, False))]
    if failing and len(anc) - len(failing) >= 3:
        anc = [a for a in anc if a not in failing]
        dropped1 = failing
    if len(anc) >= 2 and anchors is not None:
        with K._quiet():
            chk = K.anchor_check(t, anc, wf, pattern=clock,
                                 n_perm=st.get("l1_perm", 200), seed=seed)
        no_edge = list(chk.index[chk.reason.str.contains("rotation")])
        auto = isinstance(anchors, str) or hasattr(anchors, "items") or include is not None
        if no_edge and auto and len(anc) - len(no_edge) >= 3:
            anc = [a for a in anc if a not in no_edge]
            dropped2 = no_edge
    return anc, dropped1, dropped2


def analyse(name: str, t, wf, sets, st, seed, sampling, anc, anchors, include) -> None:
    out = OUT / name
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    old = pd.read_csv(A478 / name / "pattern.csv", index_col="compartment") if (A478 / name / "pattern.csv").exists() \
        else None
    # compass's stage 1 on LR' (bounds and iota skipped)
    bound, K._pattern_bound = K._pattern_bound, lambda *a, **k: np.nan
    try:
        pat = K._ORIG_PATTERN_STAGE(t, None, wf, sets, st, seed, sampling, [], 1)
    finally:
        K._pattern_bound = bound
    row = pat[["n", "LR", "p_gene", "p_shape", "p_LR", "p_LR_adj", "pattern", "LR_core", "p_LR_core"]].copy()
    row["beats_gene_sets_LR"] = pat.get("beats_gene_sets", np.nan)
    row["gene_sets_readable_LR"] = pat.get("gene_sets_readable", np.nan)
    row["initial_anchor"] = row.index.isin(anc)
    meta = dict(name=name, initial_anchors=list(map(str, anc)), anchors_arg=str(anchors)[:200], l1_perm=st["l1_perm"],
                seed=seed, a478_pattern=old is not None)
    if old is not None:
        row["n_a478"] = old.n
        row["p_C_adj"], row["pattern_C"], row["C"] = old.p_C_adj, old.pattern, old.C
        row["beats_gene_sets_C"] = old.get("beats_gene_sets", np.nan)
        row["p_C_core"] = old.get("p_C_core", np.nan)
        meta["n_match"] = bool((row.n == row.n_a478).all()) and set(row.index) == set(old.index)
        anc_f = pd.read_csv(A478 / name / "anchors.csv", index_col="compartment")
        final_old = list(anc_f.index[anc_f.anchor.astype(bool)])
        clock_C = old.pattern.eq("clock-shaped")
        clock_LR = pat.pattern.eq("clock-shaped")
        if anc:
            fC, d1C, d2C = emulate_anchors(anc, anchors, include, clock_C, t, wf, st, seed)
            fL, d1L, d2L = emulate_anchors(anc, anchors, include, clock_LR, t, wf, st, seed)
            meta.update(final_anchors_A478=final_old, final_anchors_C_emulated=fC, final_anchors_LR=fL,
                        dropped_stage1_C=d1C, dropped_rotation_C=d2C, dropped_stage1_LR=d1L, dropped_rotation_LR=d2L,
                        anchors_emulation_reproduces_A478=sorted(fC) == sorted(final_old))
        rd = pd.read_csv(A478 / name / "reading.csv", index_col="compartment") if (A478 / name / "reading.csv").exists() \
            else None
        if rd is not None and "detached" in rd:
            dC = K._detached(rd, old)
            dL = K._detached(rd, pat)
            meta["detached_rule_reproduces_A478"] = bool((dC.astype(bool) == rd.detached.astype(bool)).all())
            row["detached_A478"] = rd.detached.astype(bool).reindex(row.index)
            row["detached_C_rule"] = dC.reindex(row.index)
            row["detached_LR"] = dL.reindex(row.index)
            row["anchor_A478"] = rd.anchor.astype(bool).reindex(row.index)
    row.to_csv(out / "stage1.csv")
    if name in ("e2b_fetal", "fetal_adrenal"):  # A502 conventions on the captured table (seed 502; C as A478)
        a502 = pd.read_csv(EXP / "A502_fetal_likelihood" / "output" / "stage1.csv").query("run == @name")
        chk = []
        for i, (k, tk) in enumerate(t.groupby("compartment", sort=True)):
            r = G.likelihood_test(tk, wf, 2000, np.random.default_rng([502, i, 0]))
            c, pc, _ = G.coherence_test(tk, wf, 2000, np.random.default_rng([0, i]))
            ref = a502.set_index("compartment").loc[k]
            chk.append(dict(compartment=k, LR=r["LR"], LR_a502=ref.lr2, p_gene=r["p_gene"], p_gene_a502=ref.p2_gene,
                            p_shape=r["p_shape"], p_shape_a502=ref.p2_shape, C=c, C_a478=old.C[k], p_C=pc,
                            p_C_a478=old.p_C[k]))
        chk = pd.DataFrame(chk)
        chk["max_abs_diff"] = chk[["LR", "p_gene", "p_shape", "C", "p_C"]].sub(
            chk[["LR_a502", "p_gene_a502", "p_shape_a502", "C_a478", "p_C_a478"]].to_numpy()).abs().max(axis=1)
        chk.to_csv(out / "a502_check.csv", index=False)
    meta["seconds"] = round(time.time() - t0)
    (out / "meta.json").write_text(json.dumps(meta, indent=1, default=str))
    flips = row[(row.pattern == "clock-shaped") != (row.get("pattern_C", row.pattern) == "clock-shaped")] if old is not None else []
    log(f"{name}: {len(row)} compartments, {len(flips)} stage-1 flips, {meta['seconds']} s")


def make_run():
    def run(name, data, *args, n_jobs=None, **kw):
        for k in ("mode", "seed", "out_dir", "verbose"):
            kw.pop(k, None)
        if (OUT / name / "stage1.csv").exists() and not FORCE:
            log(f"{name}: done, skipped")
            return None

        def stop(t, data_, wf, sets, st, seed, sampling, flags, *a, **k):
            f = sys._getframe(1).f_locals
            analyse(name, t.copy(), wf, sets, st, seed, sampling, f.get("anc", []) or [], f.get("anchors"),
                    f.get("include"))
            raise _Captured

        K._ORIG_PATTERN_STAGE = K._ORIG_PATTERN_STAGE if hasattr(K, "_ORIG_PATTERN_STAGE") else K._pattern_stage
        K._pattern_stage = stop
        try:
            K.compass(data, *args, mode="paper", seed=0, n_jobs=1, **kw)
        except _Captured:
            pass
        finally:
            K._pattern_stage = K._ORIG_PATTERN_STAGE
        return None
    return run


def summary() -> None:
    runs, flips, anchors, det, det9, checks = [], [], [], [], [], []
    for d in sorted(OUT.iterdir()):
        if not (d / "stage1.csv").exists():
            continue
        s = pd.read_csv(d / "stage1.csv", index_col="compartment")
        m = json.loads((d / "meta.json").read_text())
        if "pattern_C" not in s:
            runs.append(dict(run=d.name, compartments=len(s), note="no A478 pattern.csv"))
            continue
        cC, cL = s.pattern_C.eq("clock-shaped"), s.pattern.eq("clock-shaped")
        runs.append(dict(run=d.name, compartments=len(s), clock_C=int(cC.sum()), clock_LR=int(cL.sum()),
                         C_only=int((cC & ~cL).sum()), LR_only=int((~cC & cL).sum()),
                         both=int((cC & cL).sum()), n_match=m.get("n_match"),
                         anchors_changed=sorted(m.get("final_anchors_LR", [])) != sorted(m.get("final_anchors_C_emulated", [])),
                         anchor_emulation_ok=m.get("anchors_emulation_reproduces_A478"),
                         detached_rule_ok=m.get("detached_rule_reproduces_A478")))
        for k in s.index[cC != cL]:
            r = s.loc[k]
            flips.append(dict(run=d.name, compartment=k, n=int(r.n), direction="C only" if cC[k] else "LR' only",
                              p_C_adj=r.p_C_adj, p_LR_adj=r.p_LR_adj, p_gene=r.p_gene, p_shape=r.p_shape,
                              initial_anchor=bool(r.initial_anchor)))
        if "final_anchors_LR" in m:
            for k in s.index[s.initial_anchor.astype(bool)]:
                dropC = k in (m["dropped_stage1_C"] + m["dropped_rotation_C"])
                dropL = k in (m["dropped_stage1_LR"] + m["dropped_rotation_LR"])
                if dropC != dropL or (k in m["final_anchors_C_emulated"]) != (k in m["final_anchors_LR"]):
                    anchors.append(dict(run=d.name, anchor=k, p_C_adj=s.p_C_adj[k], p_LR_adj=s.p_LR_adj[k],
                                        dropped_C=dropC, dropped_LR=dropL,
                                        dropped_by_C=("stage 1" if k in m["dropped_stage1_C"] else
                                                      "rotation" if k in m["dropped_rotation_C"] else ""),
                                        dropped_by_LR=("stage 1" if k in m["dropped_stage1_LR"] else
                                                       "rotation" if k in m["dropped_rotation_LR"] else "")))
        if "detached_LR" in s:
            for k in s.index[s.detached_C_rule.astype(bool) != s.detached_LR.astype(bool)]:
                r = s.loc[k]
                det.append(dict(run=d.name, compartment=k, detached_A478=bool(r.detached_A478),
                                detached_C_rule=bool(r.detached_C_rule), detached_LR=bool(r.detached_LR),
                                p_C_adj=r.p_C_adj, p_LR_adj=r.p_LR_adj, beats_C=r.beats_gene_sets_C,
                                beats_LR=r.beats_gene_sets_LR, anchor_set_changes=runs[-1]["anchors_changed"]))
        a509 = EXP / "A478_full_rerun" / "output_a509" / d.name / "reading.csv"  # E3 / p53b re-read (A509 intervals)
        if a509.exists() and "detached_LR" in s:
            r9 = pd.read_csv(a509, index_col="compartment")
            pat_LR = pd.DataFrame(dict(pattern=s.pattern, beats_gene_sets=s.beats_gene_sets_LR))
            dL9 = K._detached(r9, pat_LR).astype(bool)
            for k in r9.index[dL9 != r9.detached.astype(bool)]:
                det9.append(dict(run=d.name, compartment=k, detached_A509=bool(r9.detached[k]), detached_LR=bool(dL9[k]),
                                 p_LR_adj=s.p_LR_adj[k], shape_limited=bool(r9.get("shape_limited", pd.Series(False))[k])))
        checks.append(dict(run=d.name, n_match=m.get("n_match"), anchors_emulation_reproduces_A478=m.get(
            "anchors_emulation_reproduces_A478"), detached_rule_reproduces_A478=m.get("detached_rule_reproduces_A478")))
    for n, f in (("runs", runs), ("flips", flips), ("anchor_changes", anchors), ("detached_changes", det),
                 ("detached_changes_a509", det9), ("checks", checks)):
        pd.DataFrame(f).to_csv(OUT / f"{n}.csv", index=False)
    r = pd.DataFrame(runs)
    print(r.to_string(index=False))
    print(f"flips: {len(flips)}; anchor changes: {len(anchors)}; detached changes: {len(det)}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "summary":
        summary()
        raise SystemExit
    limit_threads(1)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    if sys.argv[1] == "a479":  # A511 part B: one A479 design, as scan.py score builds it
        sys.path.insert(0, str(EXP / "A479_disease_scan" / "scripts"))
        import scan as S
        name, cal = sys.argv[2], (float(sys.argv[sys.argv.index("--caliper") + 1]) if "--caliper" in sys.argv else None)
        kw = S.DESIGNS[name]()
        kw.update(S.REGISTERED.get(name, {}))
        data_ = kw.pop("data")
        if cal is not None:
            kw["match_caliper"] = cal
        make_run()(name + (f"_cal{int(round(cal * 10)):02d}" if cal is not None else ""), data_, **kw)
        raise SystemExit
    R.run = make_run()
    R.legacy_friction = lambda *a, **k: None  # the A470 loaders' friction notes: not written here
    argv = [a for a in sys.argv[1:] if a != "--force"]
    sys.argv = ["rerun.py"] + argv + (["--jobs", "1"] if "--jobs" not in argv else [])
    R.main()
