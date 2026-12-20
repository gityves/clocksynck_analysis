"""A533 power diagnostic (simulation only, after the registered power note): lead read from between-gene cross-covariances only.
c = sum_i zu_i conj(zs_i) minus the same-gene terms sum_g |l_g|^2 sum_i yu_ig ys_ig (l_g = complex projector weight), so the
variation a gene's spliced and unspliced counts share does not enter. Spliced thinned to the unspliced level (matched, 5
replicates). Gate: unspliced rows permuted within stratum (500); interval: 300 bootstrap resamples within stratum; 100 replicates.
Output ../output/power_offdiag/."""
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a533_power as A  # noqa: E402
from clocksync import lead as L  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import projector  # noqa: E402

OUT = A.OUT.parent / "power_offdiag"
N_REP, N_PERM, N_BOOT, REPS = 100, 500, 300, 5
SCEN = [("stroma", "C1"), ("cancer", "C1"), ("cancer", "C0.6"), ("cancer", "S0"), ("cancer", "S0p")]


def offdiag(sim, real, perm, boot, rng):
    if not isinstance(sim, A.Sim):
        raise RuntimeError("blindness guard")
    Lp = projector(pd.DataFrame(sim.s, columns=A.GENES), A.WF)
    l = Lp[0] + 1j * Lp[1]
    yu = L.log_fractions(sim.u, real.du, real.Z)
    ys = 0
    for _ in range(REPS):
        sm, dsm = L.depth_match(sim.s, sim.u, real.ds, real.du, real.strata, rng)
        ys = ys + L.log_fractions(sm, dsm, real.Z)
    ys = ys / REPS
    U, S = yu * l, ys * l  # n x G complex contributions

    def c(iu, is_):
        zu, zs = U[iu].sum(-2), S[is_].sum(-2)  # sums over genes
        full = (U[iu].sum(-1) * np.conj(S[is_].sum(-1))).sum(-1)
        same = (U[iu] * np.conj(S[is_])).sum(-1).sum(-1)
        return full - same
    est = c(np.arange(len(yu)), np.arange(len(yu)))
    cp = np.array([c(p, np.arange(len(yu))) for p in perm])
    norm = np.sqrt(np.sum(np.abs(U.sum(1)) ** 2) * np.sum(np.abs(S.sum(1)) ** 2))
    k = abs(est) / norm
    gate = (1 + np.sum(np.abs(cp) / norm >= k)) / (1 + len(perm))
    d = float(np.angle(est) * L.HOURS)
    draws = np.array([np.angle(c(b, b)) for b in boot]) * L.HOURS
    lo, hi = L.circular_interval(d, draws)
    return dict(delta=d, lo=lo, hi=hi, gate_p=gate, kappa=k)


def task(t):
    name, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    U_ = UNITS[name]
    rng = np.random.default_rng([533, 98, list(UNITS).index(name), rep])
    strata = U_["cancer"].strata
    perm, boot = L.permutations(strata, rng, N_PERM), L.bootstrap(strata, rng, N_BOOT)
    return [dict(unit=name, rep=rep, compartment=comp, scenario=kind,
                 **offdiag(A.simulate(U_[comp], kind, 1.0, rng), U_[comp], perm, boot, rng)) for comp, kind in SCEN]


def init(u):
    global UNITS
    UNITS = u


if __name__ == "__main__":
    units = A.load_units()
    with Pool(4, initializer=init, initargs=(units,)) as pool:
        R = pd.DataFrame([r for rows in pool.map(task, [(n, k) for n in units for k in range(N_REP)]) for r in rows])
    OUT.mkdir(parents=True, exist_ok=True)
    R.to_csv(OUT / "replicates.csv", index=False)
    R["h1"] = (R.gate_p < .05) & (R.lo > 0) & (R.hi < 6)
    R["eq"] = (R.lo > -.5) & (R.hi < .5)
    R["width"] = R.hi - R.lo
    S = R.groupby(["unit", "compartment", "scenario"]).agg(median_lead=("delta", "median"), median_width=("width", "median"),
                                                        pass_h1=("h1", "mean"), pass_eq=("eq", "mean"))
    S.to_csv(OUT / "summary.csv")
    print(S.round(3).to_string())
