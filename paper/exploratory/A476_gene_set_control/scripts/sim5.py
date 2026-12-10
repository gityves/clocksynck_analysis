"""A476 design iterations, stage 5 (person volume): the refit gene-set control (K0: half-host leverages refitted on 20
matched + 20 responsive sets, as `compass._person_volume`) vs the fit-free one (M: `moments.half_leverage` of the
clock plane against 40 off-plane planes and the 20 responsive sets). Both use the clock's fitted leverage and its
permutation p (`compass._leverage`); a call is p < 0.05 and the clock's leverage above every family's 95th percentile
(K0: the fitted leverage; M: the clock's moment leverage).

Cohort: five anchors and one target (`clocksync.simulate` design, depth 2e6, 1,500 non-clock genes), 120 donors.
K0 costs about 800 s per replicate (20 s per set refit), so it is run only where needed (`--k0`, its own files):
the no-gene-set call R0 bounds K0's power from above, and a false-call rate <= 0.05 bounds M's excess over K0.
Scenarios: null (around the clock), person03 (each person's clock amplitude scaled by exp(N(0, 0.3)) in every
compartment), shared (a person-level non-clock programme in every compartment: SD 0.35, loadings N(0, 1) on every gene,
clock genes included; no person amplitude), hours (null, sampled 8-18 h; descriptive: the window alone makes a
leverage, A400b).

    RUN_CAP_GB=10 paper/common/run.sh .../sim5.py --reps 100 --jobs 2
Outputs: ../output/stage5/<scenario>.csv.gz (one row per replicate), ../output/stage5_rates.csv (--score)
"""

from __future__ import annotations

import argparse
import importlib
import time
import warnings

import numpy as np
import pandas as pd

import sim
from clocksync.dataset import Dataset
from clocksync.moments import half_leverage, off_plane
from clocksync.pairwise import companions
from clocksync.simulate import Compartment
from clocksync.waveform import HOURS
from test_compass import _genome

C = importlib.import_module("clocksync.compass")
OUT = sim.OUT / "stage5"
ANCHORS = ["fibroblast", "endothelial cell", "pericyte", "smooth muscle", "adipocyte"]
COMPS = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05),
         "pericyte": Compartment(0.8, 0.08), "smooth muscle": Compartment(0.9 * np.exp(-0.2j), 0.06),
         "adipocyte": Compartment(0.7 * np.exp(0.4j), 0.08), "epithelial": Compartment(np.exp(0.2j), 0.1)}
SCENARIOS = ("null", "person03", "shared", "hours")
HALVINGS, PERM, SET_HALVINGS, N_SETS, N_OFF = 20, 100, 5, 20, 40  # compass fast: halvings 20, perm 500 // 5


def cohort(scenario: str, seed: int, n: int = 120):
    """`simulate` with a per-person clock amplitude (person03) and a person-level programme (shared)."""
    rng = np.random.default_rng([seed, 5])
    wf, G = sim.WF, len(sim.WF.genes)
    lo, hi = (8.0, 18.0) if scenario == "hours" else (0.0, 24.0)
    t = rng.uniform(lo, hi, n) + rng.normal(0, 1.0, n)
    amp = np.exp(rng.normal(0, 0.3, n)) if scenario == "person03" else np.ones(n)
    base = np.asarray(wf.mesor, float)
    rows = []
    for name, c in COMPS.items():
        off = rng.normal(0.0, c.mesor_sd, G)
        for si in range(n):
            zc = amp[si] * complex(c.z) * np.exp(1j * t[si] / HOURS)
            beta = np.array([zc.real, zc.imag]) + rng.normal(0.0, np.sqrt(c.psi), 2)
            lr = base + off + wf.X @ beta + rng.normal(0, 0.05, G) + rng.normal(0, 0.2)
            rows.append([f"d{si:03d}", name, 2e6, *rng.poisson(2e6 * np.exp(lr))])
    tab = pd.DataFrame(rows, columns=["donor", "compartment", "depth", *wf.genes])
    tab = _genome(tab, seed=seed + 20_000)
    if scenario == "shared":
        genes = [g for g in tab.columns if g not in ("donor", "compartment", "depth")]
        load = rng.normal(0, 1, len(genes))
        u = pd.Series(rng.normal(0, 0.35, n), index=[f"d{i:03d}" for i in range(n)]).reindex(tab.donor).to_numpy()
        X = tab[genes].to_numpy(float)
        tab[genes] = rng.poisson(X * np.exp(u[:, None] * load[None, :]))
    donors = pd.DataFrame(index=sorted(set(tab.donor)))
    return tab, donors


def replicate(scenario: str, seed: int, k0: bool = False) -> dict:
    t, donors = cohort(scenario, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = Dataset(t, anchors=ANCHORS, donors=donors)
        t0 = time.time()
        lev, null = C._leverage(ds, HALVINGS, seed, PERM)
        p = (1 + np.sum(null >= lev)) / (1 + len(null))
        sets = {kind: companions(t, N_SETS, kind, np.random.default_rng([seed, 31, j]), sim.WF)
                for j, kind in enumerate(("matched", "responsive"))}
        t1 = time.time()
        q0 = {"matched": np.nan, "responsive": np.nan}
        for kind, ws in (sets.items() if k0 else []):
            vals = []
            for w in ws:
                try:
                    vals.append(C._leverage(Dataset(t, anchors=ANCHORS, donors=donors, waveform=w), SET_HALVINGS,
                                            seed)[0])
                except (ValueError, np.linalg.LinAlgError, KeyError):
                    vals.append(np.inf)
            q0[kind] = C._q95(vals)
        t2 = time.time()
        ws = {"clock": sim.WF, **{f"off_{i}": w for i, w in enumerate(off_plane(t, sim.WF, N_OFF,
                                                                              np.random.default_rng([seed, 41])))},
              **{f"responsive_{i}": w for i, w in enumerate(sets["responsive"])}}
        ml = half_leverage(t, ws, ANCHORS, HALVINGS, seed)
        t3 = time.time()
    fam = ml.index.str.replace(r"_\d+$", "", regex=True)
    qm = {f: C._q95(ml[fam == f].fillna(0.0).to_numpy()) for f in ("off", "responsive")}
    out = dict(scenario=scenario, seed=seed, lev=lev, p=p, moment_lev=float(ml["clock"]),
               k0_matched=q0["matched"], k0_responsive=q0["responsive"], m_off=qm["off"], m_responsive=qm["responsive"],
               sec_k0=t2 - t1, sec_m=t3 - t2)
    out["call_R0"] = p < 0.05
    out["call_K0"] = (p < 0.05 and C._against_sets(lev, q0, upper=True) == "beats") if k0 else np.nan
    out["call_M"] = p < 0.05 and C._against_sets(float(ml["clock"]), qm, upper=True) == "beats"
    print(f"{scenario} seed {seed}: K0 sets {t2 - t1:.0f} s, M {t3 - t2:.1f} s", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--k0", action="store_true", help="also the refit control (about 800 s per replicate)")
    ap.add_argument("--scenarios", nargs="+", default=list(SCENARIOS))
    a = ap.parse_args()
    sim.limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.score:
        d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""]) for f in sorted(OUT.glob("*.csv.gz"))
                       if "_k0" not in f.name])
        r = d.groupby("scenario")[["call_R0", "call_K0", "call_M", "lev", "moment_lev", "sec_k0", "sec_m"]].agg(
            ["mean"]).droplevel(1, axis=1).round(3).join(d.groupby("scenario").size().rename("reps"))
        r.to_csv(sim.OUT / "stage5_rates.csv")
        print(r.to_string())
        return
    from joblib import Parallel, delayed
    for scn in a.scenarios:
        f = OUT / f"{scn}{'_k0' if a.k0 else ''}.csv.gz"
        if f.exists():
            continue
        rows = Parallel(n_jobs=a.jobs)(delayed(replicate)(scn, s, a.k0) for s in range(a.reps))
        pd.DataFrame(rows).to_csv(f, index=False)
        print(f"== {scn} done", flush=True)


if __name__ == "__main__":
    main()
