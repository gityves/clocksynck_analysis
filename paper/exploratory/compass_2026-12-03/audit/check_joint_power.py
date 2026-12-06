"""Audit, author's concern 1: is the low power of the joint reorganization verdict (Q = sum_k (offset_k / SD_k)^2,
compass `_body_stats`) under real gene noise intrinsic, or would another statistic do better?

Input: the per-compartment permutation SDs of the offset difference in the calibration runs
(`../output/reorganization_rule_aligned{,_tau0.35}/draws.csv.gz`, clock rows, null scenario; 60 + 60 donors, three
anchors and eight organs). For an RMS scatter s of the organs' offsets (anchors unchanged, as in the runs' scatter
scenarios) the power at alpha 0.05 is computed for
    Q_fixed     Q against chi-square(K), offsets fixed: noncentral chi-square with lambda = s^2 sum_organs SD_k^-2
    Q_random    Q with offsets drawn N(0, s^2) per organ (the runs' design): Q = sum_k (1 + s^2 / SD_k^2) chi2_1
                (Monte Carlo); K = 11 (anchors included, as compass) or 8 (organs only)
    W_random    the score statistic for a common scatter variance, W = sum_k (z_k^2 - 1) / SD_k^2 (Monte Carlo)
    oracle      the most powerful test when the pattern of shifts is known (one degree of freedom, lambda as above):
                an upper bound for any statistic built on these offsets
    compass_mde the RMS scatter `_mde_scatter` reports (normal approximation, fixed offsets)
and compared with the simulated rates (`rates.csv`, column P, 30 cohorts). Also: the donor factor (both arms) that brings
Q_random to 80 % power for a 1 h scatter (SD_k^2 scales with 1 / donors).

    python check_joint_power.py   ->  output/joint_power.csv, output/joint_power_summary.txt
"""

import importlib

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, norm

from common import HERE, OUT
from clocksync.config import limit_threads

limit_threads(1)

C = importlib.import_module("clocksync.compass")
RUNS = {0.05: HERE.parent / "output" / "reorganization_rule_aligned",
        0.35: HERE.parent / "output" / "reorganization_rule_aligned_tau0.35"}
ANCHORS = ("fibroblast", "endothelial cell", "pericyte")
SCATTER = (0.5, 1.0, 1.5, 2.0)
N_MC = 200_000


def sds(path):
    d = pd.read_csv(path / "draws.csv.gz", keep_default_na=False, na_values=[""])
    d = d[(d.source == "clock") & (d.scenario == "null")]
    return d.groupby("compartment").psd.median()


def mc_power(sd, organ, s, k_all, rng, factor=1.0):
    """Monte Carlo power of Q and W with organ offsets ~ N(0, s^2); thresholds from the same simulation at s = 0."""
    sd = sd / np.sqrt(factor)
    use = np.ones(len(sd), bool) if k_all else organ
    sd, org = sd[use], organ[use]
    z0 = rng.standard_normal((N_MC, len(sd)))
    q0, w0 = (z0 ** 2).sum(1), ((z0 ** 2 - 1) / sd ** 2).sum(1)
    scale = np.sqrt(1 + np.where(org, s ** 2 / sd ** 2, 0.0))
    z1 = rng.standard_normal((N_MC, len(sd))) * scale
    q1, w1 = (z1 ** 2).sum(1), ((z1 ** 2 - 1) / sd ** 2).sum(1)
    return float(np.mean(q1 > np.quantile(q0, 0.95))), float(np.mean(w1 > np.quantile(w0, 0.95)))


def main():
    rng = np.random.default_rng(7)
    rows = []
    lines = []
    for tau, path in RUNS.items():
        sd = sds(path)
        organ = ~sd.index.isin(ANCHORS)
        v = sd.to_numpy(float)
        rates = pd.read_csv(path / "rates.csv", keep_default_na=False, na_values=[""]).set_index("scenario")
        lines.append(f"tau {tau}: offset permutation SD (h, median over 30 null cohorts) anchors "
                     f"{', '.join(f'{x:.2f}' for x in v[~organ])}; organs {v[organ].min():.2f}-{v[organ].max():.2f}")
        k_all = len(v)
        sd_q = np.sqrt(2 * k_all)
        for s in SCATTER:
            lam = s ** 2 * np.sum(v[organ] ** -2.0)
            qr11, wr11 = mc_power(v, organ, s, True, rng)
            qr8, wr8 = mc_power(v, organ, s, False, rng)
            obs = {0.5: "scatter05", 1.0: "scatter1"}.get(s)
            rows.append(dict(tau=tau, rms_scatter_h=s, lam=lam,
                             Q_fixed_K11=float(ncx2.sf(chi2.isf(0.05, k_all), k_all, lam)),
                             Q_random_K11=qr11, Q_random_K8=qr8, W_random_K11=wr11, W_random_K8=wr8,
                             oracle_1df=float(ncx2.sf(chi2.isf(0.05, 1), 1, lam)),
                             simulated_P=float(rates.loc[obs, "P"]) if obs else np.nan,
                             simulated_P_sets_z=float(rates.loc[obs, "P_sets_z"]) if obs else np.nan))
        mde = C._mde_scatter(sd_q, v, (), C.ALPHA / len(C.BODY_STATS))
        mde_unadj = C._mde_scatter(sd_q, v, (), C.ALPHA)
        f80 = brentq(lambda f: mc_power(v, organ, 1.0, True, np.random.default_rng(3), f)[0] - 0.8, 0.05, 50.0,
                     xtol=0.01)
        s80 = brentq(lambda s: mc_power(v, organ, s, True, np.random.default_rng(3))[0] - 0.8, 0.2, 6.0, xtol=0.005)
        a4 = C.ALPHA / len(C.BODY_STATS)
        lam_all = lambda s_: s_ ** 2 * np.sum(v ** -2.0)  # every compartment scatters (compass's assumption)
        fixed_all = brentq(lambda s_: ncx2.sf(chi2.isf(a4, k_all), k_all, lam_all(s_)) - 0.8, 0.05, 6.0)
        fixed_org = brentq(lambda s_: ncx2.sf(chi2.isf(a4, k_all), k_all, s_ ** 2 * np.sum(v[organ] ** -2.0)) - 0.8,
                           0.05, 6.0)

        def rand_pow(s_, use_org):
            z0 = np.random.default_rng(5).standard_normal((N_MC, k_all))
            sc = np.sqrt(1 + (np.where(organ, 1.0, 0.0) if use_org else 1.0) * s_ ** 2 / v ** 2)
            z1 = np.random.default_rng(6).standard_normal((N_MC, k_all)) * sc
            return float(np.mean((z1 ** 2).sum(1) > np.quantile((z0 ** 2).sum(1), 1 - a4)))
        rand_all = brentq(lambda s_: rand_pow(s_, False) - 0.8, 0.05, 6.0, xtol=0.005)
        rand_org = brentq(lambda s_: rand_pow(s_, True) - 0.8, 0.05, 6.0, xtol=0.005)
        lines.append(f"  RMS scatter detected with 80 % power at alpha/4 (compass's level): fixed offsets, all {k_all} "
                     f"compartments scatter {fixed_all:.2f} h (organs only {fixed_org:.2f} h); random offsets, all "
                     f"{rand_all:.2f} h (organs only {rand_org:.2f} h)")
        lines.append(f"  compass _mde_scatter (no gene sets): {mde:.2f} h at Holm's first step (alpha/4), {mde_unadj:.2f} h "
                     f"at alpha 0.05; Q_random (K 11, alpha 0.05) reaches 80 % at an RMS scatter of {s80:.2f} h; a 1 h "
                     f"scatter needs {f80:.2f} x the donors of each arm (60 + 60)")
    tab = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    tab.to_csv(OUT / "joint_power.csv", index=False)
    txt = "\n".join(lines) + "\n\n" + tab.round(3).to_string(index=False)
    (OUT / "joint_power_summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
