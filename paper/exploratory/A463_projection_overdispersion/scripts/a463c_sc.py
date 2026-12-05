"""A463c, single-cell claims A423 H423.2 and A388 H388.1 re-read on the shared clock variance S = z2 V.

Run (wraps the A463b stage B5 runners `b_b5.run_a423 / run_a388` unchanged; same code, seeds, sets, permutations, task order):
  a463c.py --claim a423|a388 --extra-poisson none|estimate [--jobs N] [--check]
Only the fit-table readout is extended, by wrapping functions of the original scripts in memory (originals untouched):
  A423: `a423.matched_chunk` also returns S, z2, V, psi, n, boundary of every target (matched sets); `a423.score_cancer` also
        writes <out>/a423/score/clock_fits_<cancer>.csv (clock genes, both readouts, every non-anchor target: n, coupling, z2,
        psi, V, S, boundary). The weights of H423.2 are those of a423.tests (patients per cancer with a split, power/patients.csv).
  A388: `a388.companion_chunk` also returns S, z2, V, psi, n, boundary (cancer cells); `a388.fit_task` also writes
        <out>/clock_fits/<tag>_<readout>.csv for the main fits (tags main_new / main_all; cancer cells).
Output directory: output/A463c/{a423,a388}/{E0,E1_est}[_check]/ (--check: clock genes scrambled within stratum, as b_b5).

Summary (`--summary [--check]`, reads both modes; aggregates only; S floored at FLOOR = 1e-6 before every log, S = 0 boundary
fits kept as 0 and counted):
  S-invariance: median over read compartments of |log(S_E1 / S_E0)| for the clock (A423: cancers, c_HIGH target, per readout;
    A388: the four main fits new/all x 14/core, and the 14-gene ones alone), <= 0.2 passes (primary: 14-gene readout);
    companions: median over sets of the same per-set quantity (median over cancers / fits), reported.
  A423 H423.2 on S: patient-weighted mean S of c_HIGH over LUAD, THCA, KIRC vs the same over the matched sets (cancers
    pivoted, sets complete in all three), p = (1 + #sets >= clock) / (n + 1) as a423 for c; Holm over [p of H423.1 of the same
    mode (h423.csv, readout 14, p_primary), p on S] (core: raw p only). Pass: Holm p < 0.05 under both modes and the
    invariance check passed.
  A388 H388.1 on S: new cohorts, 14 genes primary (core reported), cancer-cell S vs matched and responsive q95 of S, share of
    sets >= clock (H388.1b: all cohorts, reported).
Outputs in output/A463c/<claim>/: <claim>_invariance.csv, <claim>_summary.csv.
"""
from __future__ import annotations

import os
import sys
import time
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "A463c"
MODES = {"none": "E0", "estimate": "E1_est"}
FLOOR, INV_MAX, H2 = 1e-6, 0.2, ("LUAD", "THCA", "KIRC")
COLS = ["n", "coupling", "z2", "psi", "V", "S", "boundary"]


def mode_dir(claim, mode, check=False):
    return OUT / claim / (MODES[mode] + ("_check" if check else ""))


def _fitrow(t, k):
    return {c: (t.loc[k, c] if c in t.columns else np.nan) for c in COLS}


# ---- wrappers (installed in the parent; picklable module-level functions for the workers) ---------------------------------

def a423_matched_chunk(Gu, classes, targets, ws, rd):
    import clocksync as cs
    from clocksync.config import limit_threads
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = []
    for i, w in ws:
        try:
            t = cs.Dataset(Gu, anchors=classes, waveform=w, mixed_strata=True).fit(n_boot=0, gate=False, targets=targets).table
            out += [dict(set=i, readout=rd, target=k, coupling=float(t.loc[k, "coupling"]),
                         **{c: v for c, v in _fitrow(t, k).items() if c != "coupling"}) for k in targets]
        except Exception as e:  # noqa: BLE001
            out.append(dict(set=i, readout=rd, error=f"{type(e).__name__}: {e}"[:200]))
    return out


def a388_companion_chunk(G, ws, rd, name):
    import a388 as M
    from clocksync.config import limit_threads
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = []
    for i, w in ws:
        try:
            t = M.dataset(G, w).fit(n_boot=0, gate=False, targets=[M.MALT]).table
            out.append(dict(cohort_set=name, readout=rd, set=i, coupling=float(t.loc[M.MALT, "coupling"]),
                            **{c: v for c, v in _fitrow(t, M.MALT).items() if c != "coupling"}))
        except Exception as e:  # noqa: BLE001
            out.append(dict(cohort_set=name, readout=rd, set=i, error=f"{type(e).__name__}: {e}"[:200]))
    return out


def a423_wrap_score_cancer(M):
    orig = M.score_cancer

    def score_cancer(c, t, args, n_set, n_swap):
        fits, matched, swaps = orig(c, t, args, n_set, n_swap)
        rows = []
        for rd, f in fits.items():
            for k in f.index:
                if k not in t["classes"]:
                    rows.append(dict(cancer=c, readout=rd, target=k.split(":", 1)[1], **_fitrow(f, k)))
        d = M.OUT / "score"
        d.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(d / f"clock_fits_{c}.csv", index=False)
        return fits, matched, swaps

    M.score_cancer = score_cancer


def a388_fit_task(table, rd, tag, targets, ref, n_boot, n_perm, wf=None):
    import a388 as M
    res = getattr(M, "_a463c_orig", M.fit_task)(table, rd, tag, targets, ref, n_boot, n_perm, wf)
    if tag.startswith("main_"):
        d = Path(os.environ["A463B_EP_LOG"]).parent / "clock_fits"
        d.mkdir(exist_ok=True)
        t = res[3]
        pd.DataFrame([dict(fit=tag, readout=rd, target=M.MALT, **_fitrow(t, M.MALT))]).to_csv(d / f"{tag}_{rd}.csv", index=False)
    return res



# ---- run -----------------------------------------------------------------------------------------------------------------

def _setup(a, claim):
    out = mode_dir(claim, a.extra_poisson, a.check)
    out.mkdir(parents=True, exist_ok=True)
    os.environ["A463B_EXTRA_POISSON"] = a.extra_poisson
    os.environ["A463B_EP_LOG"] = str(out / "ep_log")
    sc = str(HERE / "_sc")
    os.environ["PYTHONPATH"] = os.pathsep.join(p for p in (sc, os.environ.get("PYTHONPATH", "")) if p)
    import ep_patch
    ep_patch.install(a.extra_poisson)
    return out


def run(a, claim):
    warnings.filterwarnings("ignore")
    out = _setup(a, claim)
    import b_common as B  # puts scripts, A401 on sys.path
    import b_b5
    from clocksync.config import limit_threads
    limit_threads(1)
    args = SimpleNamespace(extra_poisson=a.extra_poisson, check=a.check, jobs=a.jobs, genome_jobs=2, part=claim)
    t0 = time.time()
    if claim == "a423":
        import a423 as M
        M.matched_chunk = a423_matched_chunk
        a423_wrap_score_cancer(M)
        b_b5.run_a423(args, out)
    else:
        sys.path.insert(0, str(B.A388))
        import a388 as M
        M.companion_chunk = a388_companion_chunk
        M._a463c_orig = M.fit_task
        M.fit_task = a388_fit_task
        b_b5.run_a388(args, out)
    print(f"A463c {claim} {MODES[a.extra_poisson]} done in {(time.time() - t0) / 60:.1f} min -> {out}", flush=True)


def a423_run(a):
    run(a, "a423")


def a388_run(a):
    run(a, "a388")


# ---- summaries -----------------------------------------------------------------------------------------------------------

def _hi(t, rd):
    return t[(t.readout == rd) & (t.target == "epi_high")]


def _log(x):
    return np.log(np.maximum(np.asarray(x, float), FLOOR))


def _holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj, run_ = np.empty_like(p), 0.0
    for r, j in enumerate(o):
        run_ = max(run_, (len(p) - r) * p[j])
        adj[j] = min(run_, 1.0)
    return adj


def _sfx(a):
    return "_check" if a.check else ""


def _a423_load(mode, check):
    d = mode_dir("a423", mode, check) / "a423" / "score"
    clock = pd.concat([pd.read_csv(f) for f in sorted(d.glob("clock_fits_*.csv"))], ignore_index=True)
    clock["readout"] = clock.readout.astype(str)
    mat = {f.stem.removeprefix("matched_"): pd.read_csv(f).assign(readout=lambda x: x.readout.astype(str),
                                                        target=lambda x: x.target.str.split(":", n=1).str[-1])
           for f in sorted(d.glob("matched_*.csv"))}
    return d, clock, mat


def a423_summary(a):
    L = {m: _a423_load(m, a.check) for m in MODES}
    inv, rows = [], []
    for rd in ("14", "core"):
        c0 = _hi(L["none"][1], rd).set_index("cancer").S
        c1 = _hi(L["estimate"][1], rd).set_index("cancer").S
        cs_ = sorted(set(c0.dropna().index) & set(c1.dropna().index))
        v = float(np.median(np.abs(_log(c1[cs_]) - _log(c0[cs_])))) if cs_ else np.nan
        comp = []
        for c in cs_:
            m0, m1 = (_hi(L[m][2][c], rd).set_index("set").S for m in MODES)
            ix = m0.dropna().index.intersection(m1.dropna().index)
            comp.append(pd.Series(np.abs(_log(m1[ix]) - _log(m0[ix])), name=c))
        cm = float(pd.concat(comp, axis=1).median(axis=1).median()) if comp else np.nan  # per set: median over cancers
        inv.append(dict(readout=rd, n_cancers=len(cs_), clock_median_abs_log_ratio=v, clock_pass=bool(v <= INV_MAX),
                        companions_median_abs_log_ratio=cm))
    inv = pd.DataFrame(inv)
    inv_ok = bool(inv.set_index("readout").loc["14", "clock_pass"])
    for m in MODES:
        d, clock, mat = L[m]
        w = _a423_weights(m, a.check)
        h = pd.read_csv(d / "h423.csv")
        pc = pd.read_csv(d / "per_cancer.csv")
        for rd in ("14", "core"):
            ok = set(pc[(pc.readout.astype(str) == rd) & (pc.target == "epi_high")].cancer) & set(
                pc[(pc.readout.astype(str) == rd) & (pc.target == "epi_low")].cancer)
            h2 = [c for c in H2 if c in ok and c in w.index]
            if not h2:
                continue
            wt = np.array([w[c] for c in h2], float)
            ck = _hi(clock, rd).set_index("cancer").S
            obs = float((wt * ck[h2].to_numpy()).sum() / wt.sum())
            sets = pd.DataFrame({c: _hi(mat[c], rd).set_index("set").S for c in h2}).dropna()
            mm = (sets * (wt / wt.sum())).sum(1).to_numpy()
            p_s = float((1 + np.sum(mm >= obs)) / (len(mm) + 1))
            r = dict(mode=MODES[m], readout=rd, cancers="+".join(h2), patients=int(wt.sum()), weighted_mean_S_clock=obs,
                     matched_mean_S=float(mm.mean()), matched_q95_S=float(np.quantile(mm, .95)), n_matched=len(mm),
                     share_sets_ge=float(np.mean(mm >= obs)), p_S=p_s,
                     n_clock_S0=int((ck[h2] == 0).sum()), n_matched_S0=int((sets == 0).sum().sum()))
            if rd == "14":
                p1 = float(h[(h.readout.astype(str) == "14") & (h.hypothesis == "H423.1")].p_primary.iloc[0])
                r["p_H423_1"] = p1
                r["holm_p_S"] = float(_holm([p1, p_s])[1])
                r["passes_holm"] = bool(r["holm_p_S"] < .05)
            rows.append(r)
    R = pd.DataFrame(rows)
    both = R[(R.readout == "14")].passes_holm.all() if len(R) else False
    R["h423_2_robust_on_S"] = bool(inv_ok and both)
    base = OUT / "a423"
    inv.to_csv(base / f"a423_invariance{_sfx(a)}.csv", index=False)
    R.to_csv(base / f"a423_summary{_sfx(a)}.csv", index=False)
    print(inv.to_string(index=False), R.to_string(index=False), sep="\n")


def _a423_weights(mode, check):
    """Patients per cancer with a split, as a423.tests (P[P.split].groupby(cancer).donor.nunique())."""
    P = pd.read_csv(mode_dir("a423", mode, check) / "a423" / "power" / "patients.csv", dtype={"patient": str})
    P["split"] = P.n_high.fillna(0).ge(_min_half()) & P.n_low.fillna(0).ge(_min_half())
    return P[P.split].groupby("cancer").donor.nunique()


def _min_half():
    sys.path.insert(0, str(HERE))
    import b_common  # noqa: F401  (adds A401 to sys.path)
    import a423
    return a423.MIN_HALF


def _a388_load(mode, check):
    d = mode_dir("a388", mode, check)
    fits = pd.concat([pd.read_csv(f) for f in sorted((d / "clock_fits").glob("*.csv"))], ignore_index=True)
    fits["cohort_set"] = fits.fit.str.removeprefix("main_")
    fits["readout"] = fits.readout.astype(str)
    comp = pd.read_csv(d / "companions.csv")
    comp["readout"] = comp.readout.astype(str)
    return d, fits, comp


def a388_summary(a):
    L = {m: _a388_load(m, a.check) for m in MODES}
    f0, f1 = (L[m][1].set_index(["cohort_set", "readout"]) for m in ("none", "estimate"))
    c0, c1 = (L[m][2].dropna(subset=["S"]).set_index(["cohort_set", "readout", "family", "set"]).S for m in ("none", "estimate"))
    inv = []
    for label, keys in (("all four fits", None), ("14 genes", "14")):
        ix = [k for k in f0.index.intersection(f1.index) if keys is None or k[1] == keys]
        v = float(np.median([abs(_log(f1.S[k]) - _log(f0.S[k])) for k in ix])) if ix else np.nan
        sel = c0.index.intersection(c1.index)
        sel = [k for k in sel if keys is None or k[1] == keys]
        d = pd.Series(np.abs(_log(c1[sel]) - _log(c0[sel])), index=pd.MultiIndex.from_tuples(sel))
        inv.append(dict(set=label, n_fits=len(ix), clock_median_abs_log_ratio=v, clock_pass=bool(v <= INV_MAX),
                        companions_median_abs_log_ratio=float(d.groupby(level=[0, 1, 2]).median().median()) if len(d) else np.nan))
    inv = pd.DataFrame(inv)
    inv_ok = bool(inv.iloc[1].clock_pass)
    rows = []
    for m in MODES:
        _, fits, comp = L[m]
        for (cs_, rd), r in fits.set_index(["cohort_set", "readout"]).iterrows():
            row = dict(mode=MODES[m], hypothesis="H388.1" if cs_ == "new" else "H388.1b", cohort_set=cs_, readout=rd,
                       patients=int(r.n), clock_S=float(r.S), clock_S_is_0=bool(r.S == 0))
            for fam in ("matched", "responsive"):
                s = comp[(comp.cohort_set == cs_) & (comp.readout.astype(str) == str(rd)) & (comp.family == fam)].S.dropna()
                row.update({f"{fam}_median_S": float(s.median()), f"{fam}_q95_S": float(s.quantile(.95)),
                            f"{fam}_share_ge": float((s >= r.S).mean()), f"{fam}_n_ok": int(len(s)), f"{fam}_n_S0": int((s == 0).sum())})
            row["S_above_both_q95"] = bool(row["matched_share_ge"] < .05 and row["responsive_share_ge"] < .05
                                           and r.S > row["matched_q95_S"] and r.S > row["responsive_q95_S"])
            rows.append(row)
    R = pd.DataFrame(rows)
    R["s_invariance_pass_14"] = inv_ok
    base = OUT / "a388"
    inv.to_csv(base / f"a388_invariance{_sfx(a)}.csv", index=False)
    R.to_csv(base / f"a388_summary{_sfx(a)}.csv", index=False)
    print(inv.to_string(index=False), R.to_string(index=False), sep="\n")
