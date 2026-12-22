"""A564: which null should the order-against-a-third-group test of compass use? Simulation only.

Design of the brain-death reading: a reference group (244 donors) and two arms (79 and 301), 12 compartments with the
strength, own noise, offset and presence compass reads on all donors (A558, aggregates). One-sided test of D_rho = rho(first
arm, reference) - rho(second arm, reference), arms cut to equal size.

Rules: raw (label permutations of D_rho), corrected (compass today: agreements divided by split-half reliabilities),
strength (each arm re-drawn with its own pair |r| and the reference phases: the same order at the arm's strength).

    python sim.py calibrate
    python sim.py run [--sims 400] [--jobs 16]     # output/sims.csv
    python sim.py report                           # output/rates.csv
"""
import argparse
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from clocksync.compass import order as O
from clocksync.compass.settings import HALVINGS_NULL, HALVINGS_OBSERVED
from clocksync.config import limit_threads
from clocksync.simulate import Compartment, simulate
from clocksync.waveform import HOURS, gtex

EXP = Path(__file__).resolve().parents[1]
READING = EXP.parents[0] / "A558_group_baselines/output/after/brain_death/details/reading.csv"
N_REF, N_FIRST, N_SECOND, N_ALL = 244, 79, 301, 623
GAIN, DEPTH, SPREAD = 0.5, 4e6, 1.5  # set by `calibrate`: matches the reliabilities, agreement and spread of the data
N_PERM, N_NULL = 199, 499
# scenario: (amplitude factor, psi factor, share of compartments whose offsets are exchanged) of the second arm
SCENARIOS = {"same": (1.0, 1.0, 0.0), "quieter_0.7": (0.7, 1.0, 0.0), "quieter_0.5": (0.5, 1.0, 0.0),
             "noisier_2": (1.0, 2.0, 0.0), "reorder_half": (1.0, 1.0, 0.5), "reorder_full": (1.0, 1.0, 1.0)}


SPREAD_NOW = [SPREAD]


def design() -> pd.DataFrame:
    return pd.read_csv(READING, index_col=0)[["n", "z2", "V", "psi", "offset_h"]]


def cohort(d, n, amplitude, psi, offsets, gain, depth, seed, prefix):
    parts = {k: Compartment(z=np.sqrt(r.z2 * r.V) * np.exp(1j * SPREAD_NOW[0] * offsets[k] / HOURS), psi=psi * r.psi * gain**2,
                            presence=r.n / N_ALL) for k, r in d.iterrows()}
    table = simulate(gtex(), parts, n=n, window_h=(0.0, 24.0), amplitude=amplitude * gain, depth=depth, seed=seed)[0]
    return table.assign(donor=prefix + table.donor)


def exchanged(d, share, rng) -> dict:
    """Offsets with `share` of the compartments given one another's offset (a random derangement by rotation)."""
    out = d.offset_h.to_dict()
    moved = list(rng.permutation(d.index)[: int(round(share * len(d)))])
    for a, b in zip(moved, moved[1:] + moved[:1]):
        out[a] = d.offset_h[b]
    return out


def make(d, scenario, seed, gain=GAIN, depth=DEPTH):
    amplitude, psi, share = SCENARIOS[scenario]
    rng = np.random.default_rng([seed, 1])
    s = rng.integers(2**31, size=3)
    same = d.offset_h.to_dict()
    tables = [cohort(d, N_REF, 1, 1, same, gain, depth, s[0], "r"), cohort(d, N_FIRST, 1, 1, same, gain, depth, s[1], "a"),
              cohort(d, N_SECOND, amplitude, psi, exchanged(d, share, rng), gain, depth, s[2], "b")]
    return pd.concat(tables, ignore_index=True), [np.array(sorted(t.donor.unique())) for t in tables]


def matrix(phases, donors, names):
    """Complex pair correlations of a group (unit diagonal; 0 where a pair is not read)."""
    pairs = O.pairwise.select_pairs(phases.rows, np.isin(phases.donors, donors))
    C = np.eye(len(names), dtype=complex)
    for p in pairs:
        r = O.pairwise.pair_r(phases.states, p)
        if np.isfinite(r):
            i, j = names.index(p["a"]), names.index(p["b"])
            C[i, j], C[j, i] = r, np.conj(r)
    return C


def root(C):
    value, vector = np.linalg.eigh(C)
    R = vector * np.sqrt(np.clip(value, 0, None))
    return R / np.linalg.norm(R, axis=1, keepdims=True)


def drawn_order(R, n, rng, upper):
    """Pair phases (h) of n donors with correlation root R."""
    g = (rng.standard_normal((n, len(R))) + 1j * rng.standard_normal((n, len(R)))) @ R.T.conj()
    g = g.conj()
    g -= g.mean(0)
    return np.angle((g.T @ g.conj())[upper]) * HOURS


def strength_null(phases, ref, first, second, n_draws, rng):
    names = sorted({x for p in phases.rows for x in (p["a"], p["b"])})
    upper = np.triu_indices(len(names), 1)
    Cref = matrix(phases, ref, names)
    value, vector = np.linalg.eigh(Cref)
    u = np.exp(1j * np.angle(vector[:, -1]))  # the reference phases
    same = np.outer(u, u.conj())
    n = min(len(first), len(second))
    roots = []
    for donors in (ref, first, second):
        C = np.abs(matrix(phases, donors, names)) * same
        roots.append(root(C))
    out = []
    for _ in range(n_draws):
        base = drawn_order(roots[0], len(ref), rng, upper)
        rho = [O.stats.fisher_lee(drawn_order(R, n, rng, upper) / HOURS, base / HOURS) for R in roots[1:]]
        out.append(rho[0] - rho[1])
    return np.array(out)


def one(scenario, sim, gain=GAIN, depth=DEPTH, corrected=True):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    d = design()
    table, (ref, first, second) = make(d, scenario, 1000 * list(SCENARIOS).index(scenario) + sim, gain, depth)
    phases = O.PairPhases(table, gtex())
    order = phases(ref)
    pool = np.concatenate([first, second])
    rng = np.random.default_rng([sim, 2])
    out = dict(scenario=scenario, sim=sim)

    def permuted(rng):
        p = rng.permutation(pool)
        return [p[:len(first)], p[len(first):]]

    raw, rho, _ = O._d_rho(phases, order, [first, second], rng)
    null = np.array([O._d_rho(phases, order, permuted(rng), rng)[0] for _ in range(N_PERM)])
    null = null[np.isfinite(null)]
    out.update(rho_first=rho[0], rho_second=rho[1], raw=raw, p_raw=(1 + np.sum(null >= raw)) / (1 + len(null)),
               null_sd_raw=null.std())
    drawn = strength_null(phases, ref, first, second, N_NULL, rng)
    drawn = drawn[np.isfinite(drawn)]
    out.update(p_strength=(1 + np.sum(drawn >= raw)) / (1 + len(drawn)), null_mean_strength=drawn.mean())
    if corrected:
        base = phases.reliability(ref, HALVINGS_OBSERVED, rng)
        value = O._d_rho(phases, order, [first, second], rng, base, HALVINGS_OBSERVED)[0]
        null = np.array([O._d_rho(phases, order, permuted(rng), rng, base, HALVINGS_NULL)[0] for _ in range(N_PERM)])
        null = null[np.isfinite(null)]
        out.update(corrected=value, p_corrected=(1 + np.sum(null >= value)) / (1 + len(null)))
    return out


def calibrate():
    d = design()
    for gain in (0.25, 0.35, 0.5, 0.7):
        rows = []
        for sim in range(10):
            table, (ref, first, second) = make(d, "same", sim, gain, DEPTH)
            ph = O.PairPhases(table, gtex())
            order = ph(ref)
            rows.append((ph.reliability(ref, 20, np.random.default_rng(sim)), ph.reliability(first, 20, np.random.default_rng(sim)),
                         O.agreement(ph(first), order)))
        print(gain, "reliability ref %.2f, 79 donors %.2f, rho(79, ref) %.2f" % tuple(np.median(rows, 0)), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=["calibrate", "time", "run", "report"])
    ap.add_argument("--sims", type=int, default=400)
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = EXP / "output"
    if a.stage == "calibrate":
        calibrate()
    elif a.stage == "time":
        for corrected in (False, True):
            t = time.time()
            print(one("same", 0, corrected=corrected), f"{time.time() - t:.0f} s", flush=True)
    elif a.stage == "run":
        rows, t = [], time.time()
        for scenario in SCENARIOS:
            rows += Parallel(n_jobs=a.jobs)(delayed(one)(scenario, i, corrected=i < a.sims // 2) for i in range(a.sims))
            pd.DataFrame(rows).to_csv(out / "sims.csv", index=False)
            print(f"{scenario} done ({time.time() - t:.0f} s)", flush=True)
        report()
    else:
        report()


def report():
    s = pd.read_csv(EXP / "output/sims.csv")
    rates = s.groupby("scenario", sort=False).agg(sims=("sim", "size"), rho_first=("rho_first", "median"),
                                                  rho_second=("rho_second", "median"), raw=("raw", "median"))
    for rule in ("raw", "corrected", "strength"):
        rates[f"reject_{rule}"] = s.dropna(subset=[f"p_{rule}"]).assign(hit=lambda x: x[f"p_{rule}"] < 0.05).groupby("scenario", sort=False).hit.mean()
    rates.to_csv(EXP / "output/rates.csv")
    print(rates.round(3).to_string())


if __name__ == "__main__":
    main()
