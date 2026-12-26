"""Does "shared rhythm down, own variation unchanged" (slow deaths, A554) show that organs are damped oscillators? Calculation of 2026-12-26: no data scored, not registered.

    python oscillators.py        # ../output/oscillators.csv, about two minutes

z is a tissue's clock state in the frame of the day; shared part |<z>|^2, own part var(z) over people. In health shared / own = 0.69 / 0.31 (median coupling of organs in sudden
deaths, A349). The shared part is then brought down to the value measured in slow deaths, in one of two ways: the daily signal weakens, or the tissue loses its rhythm faster.
By how much does the own part change?
  passive     z = K + noise: the tissue only responds to daily signals, no oscillator
  damped      dz/dt = -l z + K + noise
  one clock   self-sustained, |z| = 1 whatever happens, only its phase is free
  many cells  self-sustained cells, each at full amplitude whatever happens, no contact between them, periods spread (Lorentzian, half-width g). Their mean obeys exactly
              dz/dt = -g z + (f - conj(f) z^2) / 2, f = daily signal + a disturbance common to the tissue (Ott and Antonsen 2008). For small z this is the damped oscillator."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
OUT = HERE.parents[1] / "output"
HEALTH, G = 0.69 / 0.31, 0.05                                                 # shared / own; loss of step of the cells (1/h; sets the unit of time only)
PEOPLE, DAYS, STEP = 600, 30, 0.2


def many_cells(signal, disturbance, loss, tau: float) -> tuple[np.ndarray, np.ndarray]:
    """Shared and own part for arrays of parameters (the same random disturbances for all)."""
    signal, disturbance, loss = np.broadcast_arrays(*map(np.atleast_1d, (signal, disturbance, loss)))
    rng = np.random.default_rng(20261226)
    z, noise = np.zeros((PEOPLE, signal.size), complex), np.zeros((PEOPLE, 1), complex)
    keep, kick, n, seen = np.exp(-STEP / tau), np.sqrt((1 - np.exp(-2 * STEP / tau)) / 2), int(DAYS * 24 / STEP), []
    for t in range(n):
        noise = keep * noise + kick * (rng.normal(size=(PEOPLE, 1)) + 1j * rng.normal(size=(PEOPLE, 1)))
        f = signal + disturbance * noise
        z = z + STEP * (-loss * z + (f - f.conj() * z * z) / 2)
        z /= np.maximum(1, np.abs(z))
        if t > n / 3 and t % 120 == 0:
            seen.append(z)
    seen = np.array(seen)
    mean = seen.mean((0, 1))
    return np.abs(mean) ** 2, (np.abs(seen - mean) ** 2).mean((0, 1))


def health(visible: float, tau: float) -> tuple[float, float]:
    """Daily signal and disturbance at which `visible` of each cell's rhythm shows in the tissue and shared / own is that of sudden deaths."""
    first = 2 * G * visible / (1 - visible ** 2)
    signals, noises = first * np.linspace(.8, 2.4, 11), first * np.geomspace(.15, 8, 16)
    s, own = (v.reshape(len(noises), -1) for v in many_cells(np.tile(signals, len(noises)), np.repeat(noises, len(signals)), G, tau))
    at = [np.interp(visible, np.sqrt(a), signals) for a in s]
    ratio = np.array([np.interp(x, signals, np.log(a / b)) for x, a, b in zip(at, s, own)])
    disturbance = float(np.interp(-np.log(HEALTH), -ratio, noises))
    return float(np.interp(disturbance, noises, at)), disturbance


def main() -> None:
    e = pd.read_csv(HERE.parents[2] / "A554_slow_deaths/output/estimates.csv").iloc[0]
    left, seen = np.exp(e.a_slow), np.exp([e.g_slow, e.g_slow_lo, e.g_slow_hi])
    print(f"measured in slow deaths: shared part x{left:.2f}, own part x{seen[0]:.2f} ({seen[1]:.2f} to {seen[2]:.2f})")
    share = HEALTH / (1 + HEALTH)
    rows = [("passive", "daily signal weakens", 1.), ("damped", "daily signal weakens", 1.), ("damped", "rhythm lost faster", np.sqrt(left)),
            ("one clock", "daily signal weakens", (1 - left * share) / (1 - share))]
    rows = [dict(model=m, cause=c, own=o) for m, c, o in rows]
    for tau in (6, 24, 96):
        for visible in (.1, .2, .3, .4, .6, .8):
            signal, disturbance = health(visible, tau)
            base = [float(v[0]) for v in many_cells(signal, disturbance, G, tau)]
            for cause, x in (("daily signal weakens", np.geomspace(1, .08, 40)), ("rhythm lost faster", np.geomspace(1, 12, 40))):
                s, own = many_cells(signal * x, disturbance, G, tau) if cause.startswith("daily") else many_cells(signal, disturbance, G * x, tau)
                rows.append(dict(model="many cells", cause=cause, visible=visible, tau=tau, health=base[0] / base[1], shown=np.sqrt(base[0]),
                                 own=float(np.interp(-left, -s / base[0], own / base[1]))))
    T = pd.DataFrame(rows).assign(shared=left)
    T["fits"] = T.own.between(seen[1], seen[2])
    T.to_csv(OUT / "oscillators.csv", index=False)
    print(T[T.model != "many cells"][["model", "cause", "own", "fits"]].round(2).to_string(index=False))
    print(T[T.model == "many cells"].pivot_table(index=["cause", "visible"], columns="tau", values="own").round(2).to_string())
    print(T[T.model == "many cells"][["visible", "shown", "health"]].describe().loc[["min", "max"]].round(2).to_string())


if __name__ == "__main__":
    main()
