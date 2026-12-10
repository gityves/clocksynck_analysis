"""A476 stage 5 at hospital hours (exploratory, 2026-12-10): can a fit-free person-volume leverage work on a sampling
window? At 8-18 h the host states trace an arc. Radii measured from the cloud's centroid then follow each donor's
position on the arc in both half-hosts, a leverage with no person effect (`sim5.py` scenario hours: 1.00).

Candidate centrings of the half-host states before `elasticity.radius_covariance`:
- "mean": the stratum mean (current `moments.half_leverage`);
- "circle": the centre of an algebraic circle fit (Kasa) to the pooled host states of the stratum, so that radii are
  measured from the circle a constant-amplitude clock traces, wherever the window cuts it;
- "circleclock": the circle fit on the clock plane only; the families (no rhythm, no arc) keep the mean.
Each with the off-plane and responsive families (`sim5` M rule: leverage above every family's q95) and a permutation p
of the clock's moment leverage (half B permuted across donors, one permutation for every halving, 200 draws).

Scenarios (`sim5.cohort`, 120 donors, five anchors): null and person03 around the clock (0-24 h); and at 8-18 h:
null (hours), person03, shared (a person-level programme in every compartment).

    RUN_CAP_GB=10 paper/common/run.sh .../sim5_hours.py --reps 100 --jobs 16
Outputs: ../output/stage5_hours/<scenario>.csv.gz, ../output/stage5_hours_rates.csv
"""

from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

import sim
import sim5
from clocksync.elasticity import radius_covariance
from clocksync.moments import _states, off_plane
from clocksync.pairwise import companions

OUT = sim.OUT / "stage5_hours"
SCEN = {"null": ("null", (0, 24)), "person03": ("person03", (0, 24)), "hours": ("null", (8, 18)),
        "person03_hours": ("person03", (8, 18)), "shared_hours": ("shared", (8, 18))}
CENTRES = ("mean", "circle", "circleclock")  # circleclock: the circle fit on the clock plane only (families: mean)


def cohort(scn: str, seed: int, psi: float = 1.0):
    base, (lo, hi) = SCEN[scn]
    return _cohort_window(base, seed, lo, hi, psi=psi)


def _cohort_window(base, seed, lo, hi, n=120, psi=1.0):
    """`sim5.cohort` with the sampling window (lo, hi) for any base scenario; own noise multiplied by `psi` (x1 gives
    compartment couplings of about 0.6-0.75, GTEx's range; x15 was far noisier than GTEx and was discarded)."""
    from clocksync.waveform import HOURS
    rng = np.random.default_rng([seed, 5])
    wf, G = sim.WF, len(sim.WF.genes)
    t = rng.uniform(lo, hi, n) + rng.normal(0, 1.0, n)
    amp = np.exp(rng.normal(0, 0.3, n)) if base == "person03" else np.ones(n)
    mes = np.asarray(wf.mesor, float)
    rows = []
    for name, c in sim5.COMPS.items():
        off = rng.normal(0.0, c.mesor_sd, G)
        for si in range(n):
            zc = amp[si] * complex(c.z) * np.exp(1j * t[si] / HOURS)
            beta = np.array([zc.real, zc.imag]) + rng.normal(0.0, np.sqrt(c.psi * psi), 2)
            lr = mes + off + wf.X @ beta + rng.normal(0, 0.05, G) + rng.normal(0, 0.2)
            rows.append([f"d{si:03d}", name, 2e6, *rng.poisson(2e6 * np.exp(lr))])
    tab = pd.DataFrame(rows, columns=["donor", "compartment", "depth", *wf.genes])
    tab = sim5._genome(tab, seed=seed + 20_000)
    if base == "shared":
        genes = [g for g in tab.columns if g not in ("donor", "compartment", "depth")]
        load = rng.normal(0, 1, len(genes))
        u = pd.Series(rng.normal(0, 0.35, n), index=[f"d{i:03d}" for i in range(n)]).reindex(tab.donor).to_numpy()
        tab[genes] = rng.poisson(tab[genes].to_numpy(float) * np.exp(u[:, None] * load[None, :]))
    return tab, pd.DataFrame(index=sorted(set(tab.donor)))


def circle_centre(z: np.ndarray) -> complex:
    """Kasa algebraic circle fit: |z|^2 = 2 Re(z conj c) + k, least squares in (c, k)."""
    A = np.column_stack([2 * z.real, 2 * z.imag, np.ones(len(z))])
    sol, *_ = np.linalg.lstsq(A, np.abs(z) ** 2, rcond=None)
    return complex(sol[0], sol[1])


def leverages(pb, waveforms, anchors, centre, n_halvings=20, n_perm=200, seed=0):
    """{waveform: (leverage, permutation p)} for one centring; the same halvings and permutations for every plane."""
    rng = np.random.default_rng(seed)
    halves = []
    for _ in range(n_halvings):
        p = list(rng.permutation(anchors))
        halves.append((sorted(p[: len(p) // 2]), sorted(p[len(p) // 2:])))
    idx = pd.MultiIndex.from_arrays([pb.compartment, pb.donor])
    out, perms = {}, None
    for name, w in waveforms.items():
        xs, _ = _states(pb, w)
        g = pd.DataFrame({"re": xs.real, "im": xs.imag}, index=idx).groupby(level=[0, 1]).mean()
        x = g.re.unstack(0) + 1j * g.im.unstack(0)
        host = x[anchors].mean(axis=1).dropna().to_numpy(complex)
        circ = centre == "circle" or (centre == "circleclock" and name == "clock")
        c = circle_centre(host) if circ else complex(np.mean(host))
        x = x - c
        pairs = []
        for a, b in halves:
            ha, hb = x[a].mean(axis=1), x[b].mean(axis=1)
            ok = ha.notna() & hb.notna()
            pairs.append((ha[ok].to_numpy(complex), hb[ok].to_numpy(complex)))
        n = min(len(b) for _, b in pairs)
        if perms is None:
            prng = np.random.default_rng([seed, 9])
            perms = [prng.permutation(n) for _ in range(n_perm)]
        lev = float(np.median([radius_covariance(a, b)["leverage"] for a, b in pairs]))
        p = np.nan
        if name == "clock":
            null = [np.median([radius_covariance(a[:n], b[:n][q])["leverage"] for a, b in pairs]) for q in perms]
            p = (1 + np.sum(np.array(null) >= lev)) / (1 + len(null))
        out[name] = (lev, p)
    return out


def replicate(scn: str, seed: int, psi: float = 1.0) -> dict:
    t, donors = cohort(scn, seed, psi)
    sets = companions(t, sim5.N_SETS, "responsive", np.random.default_rng([seed, 31, 1]), sim.WF)
    ws = {"clock": sim.WF, **{f"off_{i}": w for i, w in enumerate(off_plane(t, sim.WF, sim5.N_OFF,
                                                                            np.random.default_rng([seed, 41])))},
          **{f"responsive_{i}": w for i, w in enumerate(sets)}}
    rec = dict(scenario=scn, seed=seed)
    for c in CENTRES:
        L = leverages(t, ws, sim5.ANCHORS, c, seed=seed)
        lev, p = L["clock"]
        fam = {f: np.nan_to_num([v[0] for k, v in L.items() if k.startswith(f + "_")], nan=0.0)
               for f in ("off", "responsive")}
        q = {f: float(np.quantile(v, 0.95)) for f, v in fam.items()}
        rec.update({f"lev_{c}": lev, f"p_{c}": p, f"call_{c}": bool(p < 0.05 and all(lev > v for v in q.values())),
                    f"perm_{c}": bool(p < 0.05)})
    print(f"{scn} seed {seed} done", flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--psi-scale", type=float, default=1.0, help="own-noise multiplier; outputs get a _psi<x> suffix")  # x1 matches GTEx coupling
    a = ap.parse_args()
    global OUT
    if a.psi_scale != 1.0:
        OUT = OUT.with_name(OUT.name + f"_psi{a.psi_scale:g}")
    sim.limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    from joblib import Parallel, delayed
    for scn in SCEN:
        f = OUT / f"{scn}.csv.gz"
        if f.exists() and "call_circleclock" not in pd.read_csv(f, nrows=1).columns:
            f.rename(f.with_suffix(".v1.gz"))  # first pass without circleclock, kept
        if not f.exists():
            pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(replicate)(scn, s, a.psi_scale) for s in range(a.reps))).to_csv(f,
                                                                                                         index=False)
    d = pd.concat([pd.read_csv(f, keep_default_na=False) for f in sorted(OUT.glob("*.csv.gz"))])
    cols = [c for c in d.columns if c.startswith(("call_", "perm_", "lev_"))]
    r = d.groupby("scenario")[cols].mean().round(3)
    r.to_csv(sim.OUT / f"{OUT.name}_rates.csv")
    print(r.to_string())


if __name__ == "__main__":
    main()
