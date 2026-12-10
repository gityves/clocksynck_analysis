"""A476 stage S: the stage-4 gene-set control under three rules on simulated cohorts (known truth).

K0  current: `Dataset.contrast` refitted on each companion set (host included); |z| = |estimate| / permutation SD; a
    failed fit, or a collapse in the compartment (z2 > 1e4 or V <= 0 in an arm), counts as reaching the clock (A463c).
K1  host-free moments (`clocksync.moments`, host = the anchors' states on the same genes).
K2  fixed clock host (`moments.clock_hosts`: the clock host per donor, leave-one-out for anchors).
K3, K3r, K4 (addenda): off-plane planes of the clock genes (`sim_k3.py`, `sim_k4.py`); K4 = moments net of counting
    noise (`moment_contrast(style="fit")`) against the off-plane and responsive families.
The call's estimate, p and Holm (over the four axes of a compartment) come from the clock's `Dataset.contrast` in
every rule; the rule only decides whether the clock beats both families' 95th percentile of |z| (20 + 20 sets).

Design (2026-12-04 `gene_set_rule.py`): `_cohort` + `_genome` (three stromal anchors, T cell, target epithelial; 1,500
non-clock genes; hospital hours) at 120 and 60 donors. Scenarios null, quiet06, quiet08, shift2, broad (target case arm),
pulse (target case arm), broad_shared (one donor programme per case donor in every compartment, SD 0.35, loadings
N(0, 1) on every gene, clock genes included) and depth05 (K4 addendum: case-arm epithelial thinned to half depth).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A476_gene_set_control/scripts/sim.py --stage sim --reps 100 --jobs 6
    python sim.py --stage time        # one replicate per size, timing only (not scored)
    python sim.py --stage score
Outputs: ../output/draws/<scenario>_<n>.csv.gz (one per cell, resumable), ../output/{rates.csv, resilience.csv}
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(ROOT / "paper"), str(ROOT / "clocksync" / "tests")]
import clocksync as cs  # noqa: E402
from clocksync import stats as S  # noqa: E402
from clocksync._core.controls import RESPONSIVE_GENES  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402
from clocksync.moments import clock_hosts, moment_contrast  # noqa: E402
from clocksync.pairwise import companions  # noqa: E402
from test_compass import _cohort, _genome  # noqa: E402

OUT = HERE.parent / "output"
WF = cs.gtex()
ANCHORS = ["fibroblast", "endothelial cell", "pericyte"]
TARGETS = ["epithelial", "T cell"]
LEVELS = ("control", "case")
SCENARIOS = ("null", "quiet06", "quiet08", "shift2", "broad", "pulse", "broad_shared", "depth05",  # depth05: K4 addendum
             "scatter3")  # design iterations after K4 (exploratory): own noise / coupling positive control
SIZES = (120, 60)
AXES = ("coupling", "volume", "noise", "offset")
COLS = dict(coupling=("d_star", "p_star"), volume=("log_z2_ratio", "p_log_z2"), noise=("log_psi_ratio", "p_log_psi"),
            offset=("offset_diff_h", "p_offset"))
N_SETS, SET_PERM, CLOCK_PERM, MOMENT_PERM = 20, 30, 200, 200
COLLAPSED_Z2 = 1e4  # as compass


def _cohort_scatter(n: int, seed: int, phase_sd_h: float):
    """As `_cohort`, with the case-arm target at full amplitude but a per-donor phase scatter (h) around the host: a
    clock change that lowers coupling through in-plane own noise only."""
    from clocksync.simulate import Compartment, simulate
    comps = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05),
             "pericyte": Compartment(0.8, 0.08), "T cell": Compartment(0.6, 0.15),
             "epithelial": Compartment(np.exp(0.2j), 0.1, mesor_sd=0),
             "epithelial_q": Compartment(np.exp(0.2j), 0.1, mesor_sd=0, phase_sd_h=phase_sd_h)}
    t, _ = simulate(WF, comps, n=n, window_h=(8, 18), seed=seed, depth=2e6)
    case = sorted(set(t.resection))[n // 2:]
    t = t[~(((t.compartment == "epithelial") & t.resection.isin(case)) |
            ((t.compartment == "epithelial_q") & ~t.resection.isin(case)))].copy()
    t["compartment"] = t.compartment.replace({"epithelial_q": "epithelial"})
    ids = sorted(set(t.resection))
    donors = pd.DataFrame({"status": ["case" if d in case else "control" for d in ids]}, index=ids)
    return t.rename(columns={"resection": "donor"}), donors


def cohort(scenario: str, seed: int, n: int):
    quiet = {"quiet06": 0.6, "quiet08": 0.8, "shift2": np.exp(-2j * np.pi * 2 / 24)}.get(scenario, 1.0)
    if scenario == "scatter3":
        t, donors = _cohort_scatter(n, seed, 3.0)
    else:
        t, donors, _ = _cohort(n=n, seed=seed, quiet=quiet)
    t = _genome(t, seed=seed + 10_000)
    rng = np.random.default_rng([seed, 7])
    genes = [c for c in t.columns if c not in ("donor", "compartment", "depth", "n_cells", "stratum")
             and pd.api.types.is_numeric_dtype(t[c])]
    case = (donors.status.reindex(t.donor) == "case").to_numpy()
    rows = np.flatnonzero((t.compartment == "epithelial").to_numpy() & case)
    load, sd, u = np.zeros(len(genes)), 0.0, None
    if scenario == "broad":
        load, sd = rng.normal(0, 1, len(genes)), 0.35
    elif scenario == "pulse":
        load, sd = np.isin(genes, list(RESPONSIVE_GENES) + ["PER1", "PER2", "NR1D1"]).astype(float), 0.5
    elif scenario == "broad_shared":  # one programme value per case donor, in every compartment
        load = rng.normal(0, 1, len(genes))
        rows = np.flatnonzero(case)
        ud = pd.Series(rng.normal(0, 0.35, len(donors)), index=donors.index)
        u = ud.reindex(t.donor.iloc[rows]).to_numpy()
    X = t[genes].to_numpy(float)
    if u is None:
        u = rng.normal(0, sd, len(rows)) if sd else np.zeros(len(rows))
    X[rows] = rng.poisson(X[rows] * np.exp(u[:, None] * load[None, :]))  # same resampling of these rows in every scenario
    if scenario == "depth05":  # case-arm epithelial counts thinned to half, no clock change (A476 K4 addendum)
        X[rows] = np.random.default_rng([seed, 53]).binomial(X[rows].astype(np.int64), 0.5)
        t.loc[t.index[rows], "depth"] = t.depth.to_numpy()[rows] / 2
    t[genes] = X
    return t, donors


def k0_read(t, donors, wf, n_perm, seed, clock=False):
    """{(compartment, axis): (estimate, sd, p)}; None when the fit fails; collapsed compartments -> inf (sets only)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            c = Dataset(t, anchors=ANCHORS, donors=donors, waveform=wf).contrast(
                "status", levels=LEVELS, targets=TARGETS, n_perm=n_perm, n_boot=0, seed=seed, host_prior="arm")
        except (ValueError, np.linalg.LinAlgError, KeyError):
            return None
    tab = c.table
    out = {}
    for k in TARGETS:
        z2 = tab.reindex(columns=[f"z2_{g}" for g in LEVELS]).loc[k].to_numpy(float) if k in tab.index else np.nan
        v = tab.reindex(columns=[f"V_{g}" for g in LEVELS]).loc[k].to_numpy(float) if k in tab.index else np.nan
        collapsed = bool(np.any(np.asarray(z2) > COLLAPSED_Z2) or np.any(np.asarray(v) <= 0))
        for a, (col, pcol) in COLS.items():
            est = float(tab.loc[k, col]) if k in tab.index and col in tab else np.nan
            nd = c.null[col][k].to_numpy(float) if c.null and col in c.null and k in c.null[col] else np.array([])
            if a == "offset":
                nd = S.wrap(nd)
            sd = float(np.nanstd(nd, ddof=1)) if np.isfinite(nd).sum() > 2 else np.nan
            p = float(tab.loc[k, pcol]) if k in tab.index and pcol in tab else np.nan
            if collapsed and not clock:
                est, sd = np.inf, 1.0
            out[(k, a)] = (est, sd, p, collapsed)
    return out


def replicate(scenario: str, seed: int, n: int) -> pd.DataFrame:
    t0 = time.time()
    t, donors = cohort(scenario, seed, n)
    rows = []
    clk = k0_read(t, donors, WF, CLOCK_PERM, seed, clock=True) or {}
    for (k, a), (est, sd, p, col) in clk.items():
        rows.append(dict(method="clock", source="clock", compartment=k, axis=a, estimate=est, sd=sd, p=p, collapsed=col))
    sets = {}
    for j, kind in enumerate(("matched", "responsive")):
        for i, w in enumerate(companions(t, N_SETS, kind, np.random.default_rng([seed, 31, j]), WF)):
            sets[f"{kind}_{i}"] = w
    for name, w in sets.items():  # K0
        r = k0_read(t, donors, w, SET_PERM, seed)
        for k in TARGETS:
            for a in AXES:
                est, sd, p, col = r[(k, a)] if r is not None else (np.inf, 1.0, np.nan, True)
                rows.append(dict(method="K0", source=name, compartment=k, axis=a, estimate=est, sd=sd, p=p,
                                 collapsed=col if r is not None else None, failed=r is None))
    ws = {"clock": WF, **sets}
    lab = donors.status
    m1 = moment_contrast(t, ws, ANCHORS, lab, LEVELS, targets=TARGETS, n_perm=MOMENT_PERM, seed=seed)
    ds = Dataset(t, anchors=ANCHORS, donors=donors)
    m2 = moment_contrast(t, ws, ANCHORS, lab, LEVELS, targets=TARGETS, host=clock_hosts(ds, TARGETS),
                         n_perm=MOMENT_PERM, seed=seed)
    for m, d in (("K1", m1), ("K2", m2)):
        d = d[d.compartment != "body"]
        rows += [dict(method=m, source=r.source, compartment=r.compartment, axis=r.axis, estimate=r.estimate, sd=r.sd)
                 for r in d.itertuples()]
    print(f"{scenario} n {n} seed {seed}: {time.time() - t0:.0f} s", flush=True)
    return pd.DataFrame(rows).assign(scenario=scenario, n=n, seed=seed)


# ---- scoring -------------------------------------------------------------------------------------------------------
def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.maximum.accumulate(np.minimum(1, p[o] * (len(p) - np.arange(len(p)))))
    out = np.empty_like(adj)
    out[o] = adj
    return out


def q95(v) -> float:
    """As compass `_q95`: NaN (not estimable) counts 0; +inf when the percentile reaches a failure."""
    v = np.where(np.isnan(v), 0.0, np.abs(v))
    if np.isposinf(np.quantile(v, 0.95, method="higher")):
        return np.inf
    return float(np.quantile(v, 0.95))


RULES = {  # the specificity rule of each candidate: families whose 95th percentile of |z| the clock must beat
    "K0": [("K0", "matched"), ("K0", "responsive")], "K1": [("K1", "matched"), ("K1", "responsive")],
    "K2": [("K2", "matched"), ("K2", "responsive")], "K3": [("K3", "off")], "K3r": [("K3", "off"), ("K1", "responsive")],
    "K4": [("K4", "off"), ("K4", "responsive")], "K5": [("K5", "off"), ("K5", "responsive")],
    "K6": [("K6", "off"), ("K6", "responsive")], "K7": [("K6", "off"), ("K6", "responsive")],
    "K8": [("K8", "off"), ("K8", "responsive")], "K9": [("K8", "off"), ("K8", "responsive")],
    "K10": [("K8", "off"), ("K8", "responsive")], "K11": [("K8", "off"), ("K8", "responsive")]}
COMPONENT = {"K5", "K6", "K7", "K8", "K9", "K10", "K11"}  # coupling is specific when what drives it is: volume (same sign) or own noise (opposite sign)
SIGNED = {"K7"}  # K7 (post hoc, after the E5 Aorta diagnosis): K6 with the z rule one-sided in the clock's direction
#                 (an increase must beat the families' 95th percentile of z, a decrease their 5th), not on |z|
ESTIMATE = {"K6": {"noise"}, "K7": {"noise"}, "K8": {"noise"}, "K9": {"noise"}, "K10": {"noise"}, "K11": {"noise"}}
NOISE_VAR = {"K11"}  # K11 (post hoc, after the fresh-seed offset scenarios): K10, with own noise beyond every family's
#                      95th (5th) percentile of the change of total target variance ("variance" rows, fit4), the most
#                      a non-clock programme adds to the target (on the clock plane it lands in the own noise)
VETO = {"K10", "K11"}  # K10 (post hoc, after an independent review of K9): K6's |z| rule, and the clock's own shared z has the
#                 volume's sign (no family tails on the shared axis: their sign depends on the target's phase geometry)
UNION = {"K9"}  # K9 (post hoc): volume specific under K8, or under K6's |z| rule when the shared covariance moves with
#                 the volume (same sign: the change is not a host-variance effect)
SHARED = {"K8", "K9", "K10", "K11"}  # K8 (post hoc): volume specific when the change of the target-host covariance along the plane's pooled
#                  direction ("shared" rows, moments style fit4) has the volume's sign and beats every family's tail of
#                  that z in the same direction (a generic shared programme moves it the same way on every plane)  # axes judged on effect sizes (beyond the families' 5 / 95th percentile in the clock's
#                               direction) instead of |z|: own-noise change in counting-noise units (moments style fit3)


def beats(g: pd.DataFrame, fams, a: str, zc=None, signed=False):
    """(clock z, beats every family's q95 of |z|, every threshold finite) on axis `a` for one compartment x replicate.
    The clock z is the candidate's own clock row unless given (K0: the clock fit's z)."""
    ok, readable = True, True
    if zc is None:  # the clock row of the first family's method (K3r: K3 and K1 clock rows are the same statistic)
        c = g[(g.method == fams[0][0]) & (g.axis == a) & (g.source == "clock")]
        zc = float(c.estimate.iloc[0] / c.sd.iloc[0]) if len(c) and c.sd.iloc[0] > 0 else np.nan
    for src, kind in fams:  # (rows of which method, family prefix)
        s = g[(g.method == src) & (g.axis == a)]
        if s.empty:
            return np.nan, False, False
        z_set = (s.estimate / s.sd).to_numpy(float)
        zk = z_set[s.source.str.startswith(kind).to_numpy()]
        q = q95(zk)
        readable &= np.isfinite(q)
        if signed and np.isfinite(q) and np.isfinite(zc):  # same direction as the clock (a NaN set counts 0)
            v = np.nan_to_num(zk, nan=0.0)
            ok &= bool(zc > np.quantile(v, 0.95)) if zc > 0 else bool(zc < np.quantile(v, 0.05))
        else:
            ok &= np.isfinite(q) and np.isfinite(zc) and abs(zc) > q
    return zc, bool(ok), bool(readable)


def beats_estimate(g: pd.DataFrame, fams, a: str, ref: str | None = None):
    """(clock estimate, beyond every family's 95th (or 5th, for a decrease) percentile of estimates, readable): the
    effect-size rule; a plane or set not estimable counts 0. `ref`: the families' axis compared with (default `a`)."""
    c = g[(g.method == fams[0][0]) & (g.axis == a) & (g.source == "clock")].estimate
    est = float(c.iloc[0]) if len(c) else np.nan
    ok = np.isfinite(est)
    for src, kind in fams:
        s = g[(g.method == src) & (g.axis == (ref or a)) & g.source.str.startswith(kind)]
        if s.empty:
            return est, False, False
        v = np.nan_to_num(s.estimate.to_numpy(float), nan=0.0)
        ok &= bool(est > np.quantile(v, 0.95)) if est > 0 else bool(est < np.quantile(v, 0.05))
    return est, bool(ok), True


def beats_shared(g, fams, zv):
    """K8 volume: (volume z, specific, readable) from the "shared" rows: same sign as the volume change and beyond
    every family's 95th (5th, for a decrease) percentile of the shared z."""
    zs, ok, readable = beats(g, fams, "shared", signed=True)
    return zv, bool(ok and np.isfinite(zv) and np.sign(zs) == np.sign(zv)), readable


def judge(g, m, fams, a):
    """One candidate's (sign carrier, beats, readable) on axis `a`."""
    if a in ESTIMATE.get(m, ()):
        return beats_estimate(g, fams, a, "variance" if a == "noise" and m in NOISE_VAR else None)
    if a == "volume" and m in SHARED:
        zv, ok6, r6 = beats(g, fams, "volume")
        if m in VETO:
            zs = beats(g, fams, "shared")[0]
            return zv, bool(ok6 and np.isfinite(zs) and np.sign(zs) == np.sign(zv)), r6
        zv, ok8, r8 = beats_shared(g, fams, zv)
        if m in UNION:
            zs = beats(g, fams, "shared")[0]
            return zv, bool(ok8 or (ok6 and np.isfinite(zs) and np.sign(zs) == np.sign(zv))), r6 and r8
        return zv, ok8, r8
    return beats(g, fams, a, signed=m in SIGNED)


def score(d: pd.DataFrame):
    rows, res = [], []
    for (scn, n, seed, k), g in d.groupby(["scenario", "n", "seed", "compartment"]):
        clk = g[g.method == "clock"].set_index("axis")
        if clk.empty:
            continue
        ph = dict(zip(clk.index, holm(clk.p.to_numpy(float))))
        for a in AXES:
            est, sd = clk.loc[a, "estimate"], clk.loc[a, "sd"]
            sig = bool(ph[a] < 0.05 and np.isfinite(est))
            rec = dict(scenario=scn, n=n, seed=seed, compartment=k, axis=a, R0=sig)
            for m, fams in RULES.items():
                if m in COMPONENT and a == "coupling":
                    zv, okv, rv = judge(g, m, fams, "volume")
                    zn, okn, rn = judge(g, m, fams, "noise")
                    zk, _, _ = beats(g, fams, "coupling")
                    ok = sig and ((okv and np.sign(zv) == np.sign(zk)) or (okn and np.sign(zn) == -np.sign(zk)))
                    readable = rv and rn
                elif a == "volume" and m in SHARED:
                    _, ok, readable = judge(g, m, fams, a)
                    ok = sig and ok
                elif a in ESTIMATE.get(m, ()):
                    _, ok, readable = judge(g, m, fams, a)
                    ok = sig and ok
                else:
                    zc, ok, readable = beats(g, fams, a, None if fams[0][0] != "K0" else (est / sd if sd > 0 else np.nan),
                                             signed=m in SIGNED)
                    ok = sig and ok
                rec[m] = bool(ok)
                res.append(dict(scenario=scn, n=n, seed=seed, compartment=k, axis=a, method=m, readable=readable))
            rows.append(rec)
    r = pd.DataFrame(rows).rename(columns={"axis": "readout"})  # pandas: a column named "axis" breaks .agg
    gb = r.groupby(["scenario", "n", "compartment", "readout"])
    rates = gb[["R0", *RULES]].mean().round(3).join(gb.size().rename("reps"))
    rs = pd.DataFrame(res).groupby(["method", "n"]).readable
    resil = pd.concat([rs.mean().rename("readable"), rs.size().rename("cells")], axis=1)
    return rates, resil


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["sim", "time", "score"], required=True)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads(1)
    (OUT / "draws").mkdir(parents=True, exist_ok=True)
    if a.stage == "time":
        for n in SIZES:
            replicate("null", 900, n)  # timing seed, outside the scored seeds
        return
    if a.stage == "sim":
        from joblib import Parallel, delayed
        for n in SIZES:
            for scn in SCENARIOS:
                f = OUT / "draws" / f"{scn}_{n}.csv.gz"
                if f.exists():
                    continue
                parts = Parallel(n_jobs=a.jobs)(delayed(replicate)(scn, s, n) for s in range(a.reps))
                pd.concat(parts, ignore_index=True).to_csv(f, index=False)
                print(f"== {scn} n {n} done", flush=True)
        return
    files = [f for sub in sorted(OUT.glob("draws*")) for f in sorted(sub.glob("*.csv.gz"))]
    # the scenario from the file name: read_csv parses the string "null" as NaN
    d = pd.concat([pd.read_csv(f).assign(scenario=f.name.removesuffix(".csv.gz").rsplit("_", 1)[0]) for f in files],
                  ignore_index=True)
    rates, resil = score(d)
    rates.to_csv(OUT / "rates.csv")
    resil.to_csv(OUT / "resilience.csv")
    print(resil.to_string())
    print(rates.to_string())


if __name__ == "__main__":
    main()
