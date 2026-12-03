"""A457 (registered 2026-12-02): are the organ clocks of brain-dead donors reset by the clinical event that brought them
into intensive care (intubation), and free-running since?

Models for the host phase phi at death (t: hour of death; Delta: hours on the ventilator; W = 2 pi / 24):
  wall   phi - W t          constant;
  reset  phi - W Delta      constant (primary);
  frozen phi - W (t - Delta) constant (descriptive).
R = |mean exp(i (phi - model angle))|.
H457 PASS: (i) R_reset above the 95th percentile of 2000 permutations of Delta among donors (t kept) and (ii) the 90 % paired
donor-bootstrap interval of R_reset - R_wall above 0 (2000 resamples, host not refitted).

Stage `power` (implemented; no observed host phase): the real design (organ donors, Hardy 0, >= 2 of the 12 A317 tissues,
hour of death and ventilation time recorded), simulated phases: each donor's phase comes from the reset model with
probability p_r, from the wall model with probability p_w, else uniform, with von Mises noise of mean resultant A = 0.8
around the model angle; p_r = R_reset / A, p_w = 0.17 / A (the observed wall alignment). True R_reset 0, 0.15, 0.20, 0.30,
0.40; 1000 replicates each; one set of 2000 permutations and 2000 bootstrap resamples shared by all replicates.
Decidable if power >= 0.8 at true R_reset 0.30. Stage `power_b` (A457b, criterion (i) only): the same simulation plus a\nfrozen truth (R 0.30); decidable if power >= 0.8 at 0.30 and the pass rate under wall-only and frozen truths <= 0.075.\nStage `power_c` (A457c: (i) and R_reset > R_frozen; frozen\ntruths 0.15 / 0.30 / 0.40; all false-pass rates <= 0.075). Stages `check`, `score`: not yet implemented.
Aggregates only (GTEx controlled access).

    python score_a457.py --stage power | power_b | power_c
Outputs (`../output/`): power.csv, design.csv, power_b.csv, power_c.csv.
"""
import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "A109_coupling_nulls" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import _helpers as H  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_PERM, N_BOOT, N_REP = 457, 2000, 2000, 1000
W = 2 * np.pi / 24
A_NOISE, R_WALL = 0.8, 0.17
TRUE_RESET = (0.0, 0.15, 0.20, 0.30, 0.40)
OPO = "Organ Donor (OPO)"


def design():
    """Hour of death t and ventilation time Delta (h) of the organ donors in the A317 tissue set (memory only)."""
    T = H.Tissues(0, 0)
    ph = gtex.phenotypes(["COHORT", "DTHVNTD", "DTHVNTDU"]).reindex(T.donors)
    vh = pd.to_numeric(ph.DTHVNTD.where(ph.DTHVNTDU.astype(str).str.lower().str.startswith("hour")), errors="coerce")
    keep = (T.hardy == 0) & (ph.COHORT.to_numpy() == OPO) & np.isfinite(T.tod) & vh.notna().to_numpy()
    return T.tod[keep], vh.to_numpy(float)[keep]


def kappa_for(A: float) -> float:
    """Von Mises concentration with mean resultant length A (bisection on I1 / I0)."""
    from scipy.special import i0e, i1e
    lo, hi = 1e-6, 500.0
    for _ in range(200):
        k = 0.5 * (lo + hi)
        lo, hi = (k, hi) if i1e(k) / i0e(k) < A else (lo, k)
    return 0.5 * (lo + hi)


def R(phi, ang) -> np.ndarray:
    """Alignment of phases (..., n) with model angles (..., n), over the last axis."""
    return np.abs(np.exp(1j * (phi - ang)).mean(-1))


def stage_power():
    t0 = time.time()
    t, d = design()
    n = len(t)
    rng = np.random.default_rng(SEED)
    perm = np.array([rng.permutation(n) for _ in range(N_PERM)])
    boot = rng.integers(0, n, (N_BOOT, n))
    kap = kappa_for(A_NOISE)
    a_wall, a_reset, a_frozen = W * t, W * d, W * (t - d)
    pd.DataFrame([dict(n_donors=n, delta_q25=np.percentile(d, 25), delta_median=np.median(d), delta_q75=np.percentile(d, 75),
                       delta_mod24_R=float(np.abs(np.exp(1j * a_reset).mean())),
                       wall_vs_reset_angle_R=float(R(a_wall, a_reset)))]).to_csv(OUT / "design.csv", index=False)
    rows = []
    for rr in TRUE_RESET:
        p_r, p_w = rr / A_NOISE, R_WALL / A_NOISE
        stats = []
        for _ in range(N_REP):
            u = rng.random(n)
            base = np.where(u < p_r, a_reset, np.where(u < p_r + p_w, a_wall, rng.uniform(0, 2 * np.pi, n)))
            phi = base + rng.vonmises(0.0, kap, n)
            r_reset, r_wall, r_frozen = R(phi, a_reset), R(phi, a_wall), R(phi, a_frozen)
            null = R(phi[None, :], a_reset[perm])
            q95 = np.quantile(null, 0.95)
            diff = R(phi[boot], a_reset[boot]) - R(phi[boot], a_wall[boot])
            lo90 = np.quantile(diff, 0.05)
            stats.append((r_reset, r_wall, r_frozen, q95, lo90, r_reset > q95, lo90 > 0, (r_reset > q95) and (lo90 > 0),
                          R(phi[None, :], a_frozen[perm]).__ge__(r_frozen).mean() <= 0.05))
        s = np.array(stats, float)
        rows.append(dict(true_R_reset=rr, p_reset=p_r, p_wall=p_w, mean_R_reset=s[:, 0].mean(), mean_R_wall=s[:, 1].mean(),
                         mean_R_frozen=s[:, 2].mean(), mean_perm_q95=s[:, 3].mean(), rate_i=s[:, 5].mean(),
                         rate_ii=s[:, 6].mean(), power_H457=s[:, 7].mean(), frozen_above_null=s[:, 8].mean()))
        print(f"true R_reset {rr:.2f}: pass rate {s[:, 7].mean():.3f} ({time.time() - t0:.0f}s)", flush=True)
    p = pd.DataFrame(rows)
    p["decidable"] = bool(p.loc[p.true_R_reset == 0.30, "power_H457"].iloc[0] >= 0.8)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.round(3).to_string(index=False))


def stage_power_b():
    """A457b: criterion (i) only; truths reset (wall 0.17 mixed in) and frozen (R 0.30, wall 0.17, no reset)."""
    t0 = time.time()
    t, d = design()
    n = len(t)
    rng = np.random.default_rng(SEED + 1)
    perm = np.array([rng.permutation(n) for _ in range(N_PERM)])
    kap = kappa_for(A_NOISE)
    a_wall, a_reset, a_frozen = W * t, W * d, W * (t - d)
    truths = [("reset", r, a_reset) for r in TRUE_RESET] + [("frozen", 0.30, a_frozen)]
    rows = []
    for kind, rr, a_true in truths:
        p_r, p_w = rr / A_NOISE, R_WALL / A_NOISE
        hit, rres = [], []
        for _ in range(N_REP):
            u = rng.random(n)
            base = np.where(u < p_r, a_true, np.where(u < p_r + p_w, a_wall, rng.uniform(0, 2 * np.pi, n)))
            phi = base + rng.vonmises(0.0, kap, n)
            r_reset = R(phi, a_reset)
            hit.append(r_reset > np.quantile(R(phi[None, :], a_reset[perm]), 0.95))
            rres.append(r_reset)
        rows.append(dict(truth=kind, true_R=rr, p_true=p_r, p_wall=p_w, mean_R_reset=float(np.mean(rres)),
                         pass_rate=float(np.mean(hit))))
        print(f"{kind} {rr:.2f}: pass rate {np.mean(hit):.3f} ({time.time() - t0:.0f}s)", flush=True)
    p = pd.DataFrame(rows)
    pw = p.query("truth == 'reset' and true_R == 0.30").pass_rate.iloc[0]
    t1 = max(p.query("truth == 'reset' and true_R == 0.0").pass_rate.iloc[0], p.query("truth == 'frozen'").pass_rate.iloc[0])
    p["decidable"] = bool(pw >= 0.8 and t1 <= 0.075)
    p.to_csv(OUT / "power_b.csv", index=False)
    print(p.round(3).to_string(index=False))


def stage_power_c():
    """A457c: (i) R_reset above its Delta-permutation q95 and (ii') R_reset > R_frozen; descriptive "held" reading."""
    t0 = time.time()
    t, d = design()
    n = len(t)
    rng = np.random.default_rng(SEED + 2)
    perm = np.array([rng.permutation(n) for _ in range(N_PERM)])
    kap = kappa_for(A_NOISE)
    a_wall, a_reset, a_frozen = W * t, W * d, W * (t - d)
    a_frozen_perm = W * (t[None, :] - d[perm])
    truths = [("reset", r, a_reset) for r in TRUE_RESET] + [("frozen", r, a_frozen) for r in (0.15, 0.30, 0.40)]
    rows = []
    for kind, rr, a_true in truths:
        p_r, p_w = rr / A_NOISE, R_WALL / A_NOISE
        out = []
        for _ in range(N_REP):
            u = rng.random(n)
            base = np.where(u < p_r, a_true, np.where(u < p_r + p_w, a_wall, rng.uniform(0, 2 * np.pi, n)))
            phi = base + rng.vonmises(0.0, kap, n)
            r_res, r_fro = R(phi, a_reset), R(phi, a_frozen)
            q_res = np.quantile(R(phi[None, :], a_reset[perm]), 0.95)
            q_fro = np.quantile(R(phi[None, :], a_frozen_perm), 0.95)
            out.append(((r_res > q_res) and (r_res > r_fro), (r_fro > q_fro) and (r_fro > r_res), r_res, r_fro))
        o = np.array(out, float)
        rows.append(dict(truth=kind, true_R=rr, p_true=p_r, p_wall=p_w, mean_R_reset=o[:, 2].mean(),
                         mean_R_frozen=o[:, 3].mean(), pass_rate=o[:, 0].mean(), held_reading_rate=o[:, 1].mean()))
        print(f"{kind} {rr:.2f}: pass {o[:, 0].mean():.3f}, held {o[:, 1].mean():.3f} ({time.time() - t0:.0f}s)", flush=True)
    p = pd.DataFrame(rows)
    pw = p.query("truth == 'reset' and true_R == 0.30").pass_rate.iloc[0]
    t1 = max(p.query("truth == 'reset' and true_R == 0.0").pass_rate.iloc[0], p.query("truth == 'frozen'").pass_rate.max())
    p["decidable"] = bool(pw >= 0.8 and t1 <= 0.075)
    p.to_csv(OUT / "power_c.csv", index=False)
    print(p.round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "power_b", "power_c", "check", "score"], required=True)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "power":
        stage_power()
    elif a.stage == "power_b":
        stage_power_b()
    elif a.stage == "power_c":
        stage_power_c()
    else:
        raise SystemExit("check and score follow if H457b is decidable")


if __name__ == "__main__":
    main()
