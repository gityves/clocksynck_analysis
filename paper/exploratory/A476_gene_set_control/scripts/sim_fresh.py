"""A476 K10 validation on fresh seeds (post hoc design, checked on data it was not tuned on; 2026-12-10).

K7-K10 were designed on seeds 0-99 of the stage-S cohorts. This pass redraws every stage-S scenario at seeds 100-199
(120 donors; null also at 60) and adds the phase geometries an independent review found K9 failing on: the target at a
phase offset of 2, 4, 6, 8 or 12 h to the anchors, with or without a person-level programme shared by every compartment
(broad_shared, SD 0.35), with the target's loadings equal to the host's (rho 1) or opposite (rho -1), and a power check
(amplitude x0.6) at 6 h. Per replicate: the clock fit (Holm over the four axes, as `sim.score`) and the fit4 moment
families (40 off-plane planes, 20 responsive sets), body rows kept.

Scored with `sim.score` for K6 (the |z| rule on the fit4 axes), K10 (K6 plus the sign check of the clock's shared
covariance z) and K11 (K10 with own noise compared with the families' change of total target variance). Body rows (descriptive): the share of replicates with |body z| > 1.96 whose K6 / K10 state is "beats".

    RUN_CAP_GB=30 paper/common/run.sh .../sim_fresh.py --jobs 16
    ... sim_fresh.py --jobs 16 --psi-scale 15   # own noise at the GTEx level
Outputs: ../output/fresh<tag>/<scenario>.csv.gz (draws), ../output/fresh<tag>_rates.csv, ../output/fresh<tag>_body.csv
"""

from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd

import sim
from clocksync.moments import moment_contrast, off_plane
from clocksync.pairwise import companions
from clocksync.simulate import Compartment, simulate
from test_compass import _genome

OUT = sim.OUT / "fresh"
SEEDS = range(100, 200)
STAGE_S = [("null", 60), *[(s, 120) for s in sim.SCENARIOS]]
GEOM = {f"off{h}_{k}": (h, rho, q) for h in (2, 4, 6, 8, 12)
        for k, rho, q in (("null", None, 1.0), ("bs", 1.0, 1.0), ("anti", -1.0, 1.0))}
GEOM["off6_quiet06"] = (6, None, 0.6)


def cohort_geom(scn: str, seed: int, n: int = 120):
    """The stage-S compartments with the target (epithelial) at a phase offset to the anchors in both arms; optional
    person-level programme in every compartment of the case arm (target loadings rho x the host's) and a case-arm
    amplitude change of the target."""
    h, rho, quiet = GEOM[scn]
    zt = np.exp(-2j * np.pi * h / 24)
    comps = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05),
             "pericyte": Compartment(0.8, 0.08), "T cell": Compartment(0.6, 0.15),
             "epithelial": Compartment(zt, 0.1, mesor_sd=0)}
    t, _ = simulate(sim.WF, comps, n=n, window_h=(8, 18), seed=seed, depth=2e6)
    ids = sorted(set(t.resection))
    case = set(ids[n // 2:])
    donors = pd.DataFrame({"status": ["case" if d in case else "control" for d in ids]}, index=ids)
    t = t.rename(columns={"resection": "donor"}).reset_index(drop=True)
    t = _genome(t, seed=seed + 10_000)
    genes = [c for c in t.columns if c not in ("donor", "compartment", "depth", "n_cells", "stratum")
             and pd.api.types.is_numeric_dtype(t[c])]
    rng = np.random.default_rng([seed, 7])
    X = t[genes].to_numpy(float)
    isc = t.donor.isin(case).to_numpy()
    if quiet != 1.0:  # amplitude change of the target's clock genes in the case arm (log-linear in the waveform)
        k = np.flatnonzero(isc & (t.compartment == "epithelial").to_numpy())
        g = [genes.index(x) for x in sim.WF.genes]
        lx = np.log(X[np.ix_(k, g)] + 0.5)
        mu = lx.mean(axis=0)
        X[np.ix_(k, g)] = rng.poisson(np.exp(mu + quiet * (lx - mu)))
    if rho is not None:
        load = rng.normal(0, 1, len(genes))
        load_t = rho * load
        rows = np.flatnonzero(isc)
        u = pd.Series(rng.normal(0, 0.35, n), index=ids).reindex(t.donor.iloc[rows]).to_numpy()
        L = np.where((t.compartment.iloc[rows] == "epithelial").to_numpy()[:, None], load_t[None, :], load[None, :])
        X[rows] = rng.poisson(X[rows] * np.exp(u[:, None] * L))
    t[genes] = X
    return t, donors


def _scale_psi(scale: float):
    """Every simulated compartment's own noise psi x `scale` (GTEx readings give psi about 10-20x the stage-S values),
    by wrapping `clocksync.simulate.simulate` where the cohort builders call it."""
    import dataclasses
    import clocksync.simulate as S
    import test_compass as T
    base = getattr(S.simulate, "_base", S.simulate)

    def wrapped(wf, comps, *a, **kw):
        return base(wf, {k: dataclasses.replace(c, psi=c.psi * scale) for k, c in comps.items()}, *a, **kw)
    wrapped._base = base
    for mod in (S, T, globals()):
        if isinstance(mod, dict):
            mod["simulate"] = wrapped
        else:
            mod.simulate = wrapped


def replicate(scn: str, seed: int, n: int, psi: float = 1.0) -> pd.DataFrame:
    if psi != 1.0:
        _scale_psi(psi)
    t0 = time.time()
    t, donors = cohort_geom(scn, seed, n) if scn in GEOM else sim.cohort(scn, seed, n)
    rows = []
    clk = sim.k0_read(t, donors, sim.WF, sim.CLOCK_PERM, seed, clock=True) or {}
    for (k, a), (est, sd, p, col) in clk.items():
        rows.append(dict(method="clock", source="clock", compartment=k, axis=a, estimate=est, sd=sd, p=p))
    ws = {"clock": sim.WF,
          **{f"off_{i}": w for i, w in enumerate(off_plane(t, sim.WF, 40, np.random.default_rng([seed, 41])))},
          **{f"responsive_{i}": w for i, w in enumerate(companions(t, sim.N_SETS, "responsive",
                                                                     np.random.default_rng([seed, 31, 1]), sim.WF))}}
    m = moment_contrast(t, ws, sim.ANCHORS, donors.status, sim.LEVELS, targets=sim.TARGETS, n_perm=200, seed=seed,
                        style="fit4")
    rows += [dict(method="K8", source=r.source, compartment=r.compartment, axis=r.axis, estimate=r.estimate, sd=r.sd)
             for r in m.itertuples()]
    print(f"{scn} n {n} seed {seed}: {time.time() - t0:.0f} s", flush=True)
    return pd.DataFrame(rows).assign(scenario=scn, n=n, seed=seed)


def body_rates(d: pd.DataFrame) -> pd.DataFrame:
    """Body rows: share of replicates with |clock body z| > 1.96 and a K6 / K10 "beats" state, per scenario x axis."""
    out = []
    b = d[(d.method == "K8") & (d.compartment == "body")]
    for (scn, n, seed), g in b.groupby(["scenario", "n", "seed"]):
        g = g.assign(compartment="epithelial")  # sim.judge reads one compartment's rows
        for a in ("volume", "noise", "offset"):
            c = g[(g.source == "clock") & (g.axis == a)]
            z = float(c.estimate.iloc[0] / c.sd.iloc[0]) if len(c) and c.sd.iloc[0] > 0 else np.nan
            sig = bool(np.isfinite(z) and abs(z) > 1.96)
            rec = dict(scenario=scn, n=n, seed=seed, axis=a, sig=sig)
            for m in ("K6f", "K10", "K11"):
                rec[m] = sig and bool(sim.judge(g, m, sim.RULES[m], a)[1])
            out.append(rec)
    r = pd.DataFrame(out)
    return r.groupby(["scenario", "n", "axis"])[["sig", "K6f", "K10", "K11"]].mean().round(3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--psi-scale", type=float, default=1.0, help="own-noise multiplier; outputs under fresh_psi<x>")
    a = ap.parse_args()
    global OUT
    tag = "" if a.psi_scale == 1.0 else f"_psi{a.psi_scale:g}"
    OUT = OUT.with_name(OUT.name + tag)
    sim.limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    # the rules scored: K6 on the fit4 axes (identical to fit3's) and K10
    sim.RULES = {k: [("K8", "off"), ("K8", "responsive")] for k in ("K6f", "K10", "K11")}
    sim.COMPONENT |= {"K6f"}
    sim.ESTIMATE["K6f"] = {"noise"}
    if not a.score:
        from joblib import Parallel, delayed
        for scn, n in STAGE_S + [(g, 120) for g in GEOM]:
            f = OUT / f"{scn}_{n}.csv.gz"
            if f.exists():
                continue
            parts = Parallel(n_jobs=a.jobs)(delayed(replicate)(scn, s, n, a.psi_scale) for s in SEEDS)
            pd.concat(parts, ignore_index=True).to_csv(f, index=False)
            print(f"== {scn} n {n} done", flush=True)
    d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""]).assign(
        scenario=f.name.removesuffix(".csv.gz").rsplit("_", 1)[0]) for f in sorted(OUT.glob("*.csv.gz"))],
        ignore_index=True)
    rates, resil = sim.score(d[d.compartment != "body"])
    rates.to_csv(sim.OUT / f"fresh{tag}_rates.csv")
    body = body_rates(d)
    body.to_csv(sim.OUT / f"fresh{tag}_body.csv")
    print(resil.to_string())
    print(rates.to_string())
    print(body.to_string())


if __name__ == "__main__":
    main()
