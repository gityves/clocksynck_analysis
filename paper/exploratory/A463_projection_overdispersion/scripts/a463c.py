"""A463c: are the claims A463b found sensitive clock-specific on the shared clock variance S = z2 V?

    a463c.py --claim b2 --extra-poisson none|estimate [--jobs 6] [--check] [--scramble]   # run (long: via run.sh)
    a463c.py --claim b2 --summary [--check] [--scramble]                                   # statistics from both modes
claims: b2 (A271 Part B periphery, 27 tissues; implemented), a423 | a388 | b3cal (stubs, to be added).

B2 run: the A463b stage B wrapper `b12_wrap.py b2_a271` (same code, seeds, sets) with `--save-tissues`, written to
`output/A463c/b2/{E0,E1_est}[_check|_scrambled_check]/`; besides the unchanged a104_sets.csv / a104_tests.csv it writes
a104_set_tissues.csv (set, kind, tissue, S, z2, V, psi, coupling, own_amplitude, boundary; periphery; kind clock | matched |
responsive).

B2 summary (registered statistics; aggregates only, no donor rows). S floor: S is floored at FLOOR = 1e-6 before every
log (boundary fits, z2 = 0, enter as S = 0); the number of clock and companion S = 0 entries is reported.
 (i) S-invariance: median over tissues of |log(S_E1 / S_E0)| for the clock (passes if <= 0.2); for the companions the
     same median per set, then the median over sets (reported). If the clock check fails B2 is "not decided".
 (ii) per mode and family (matched, responsive): median over tissues of log(S_clock / median_sets S_set) with a 90 %
     bootstrap-over-tissues interval (2000 resamples, seed 463); tissues with clock S above the family's per-tissue q95 of
     S; pass = interval excludes 0 with median > 0 AND >= 14 of 27 tissues above the matched q95.
Outputs: b2_summary.csv (per mode x family), b2_invariance.csv, b2_per_tissue.csv (per mode, tissue, family: clock S,
median and q95 of companion S, log ratio).
"""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "A463c"
MODES = {"none": "E0", "estimate": "E1_est"}
FLOOR, N_BOOT, SEED, MIN_ABOVE, INV_MAX = 1e-6, 2000, 463, 14, 0.2


def tag(mode, check=False, scramble=False):
    return MODES[mode] + ("_scrambled_check" if scramble else "_check" if check else "")


def b2_dir(mode, check=False, scramble=False):
    return OUT / "b2" / tag(mode, check, scramble)


def b2_run(a):
    out = b2_dir(a.extra_poisson, a.check, a.scramble)
    out.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-u", str(HERE / "b12_wrap.py"), "b2_a271", "--extra-poisson", a.extra_poisson,
           "--jobs", str(a.jobs), "--save-tissues"]
    cmd += (["--check"] if a.check else []) + (["--scramble"] if a.scramble else []) + ["--out", str(out)]  # last --out wins
    subprocess.run(cmd, check=True)


def _load(mode, check, scramble):
    d = b2_dir(mode, check, scramble) / ("a104_set_tissues" + ("_check" if check else "") + ".csv")
    return pd.read_csv(d)


def _wide(t):
    """sets x tissues matrix of S (NaN where the fit failed)."""
    return t.pivot(index="set", columns="tissue", values="S")


def _log(x):
    return np.log(np.maximum(x, FLOOR))


def b2_summary(a):
    T = {m: _load(m, a.check, a.scramble) for m in MODES}
    W = {m: _wide(T[m]) for m in MODES}
    kind = {m: T[m].drop_duplicates("set").set_index("set").kind for m in MODES}
    clock = {m: W[m][kind[m] == "clock"].iloc[0] for m in MODES}
    tis = sorted(set(clock["none"].dropna().index) & set(clock["estimate"].dropna().index))
    # (i) invariance
    inv = [dict(family="clock", median_abs_log_ratio=float(np.median(np.abs(_log(clock["estimate"][tis]) - _log(clock["none"][tis])))),
                n_tissues=len(tis), threshold=INV_MAX)]
    for fam in ("matched", "responsive"):
        s0, s1 = W["none"][kind["none"] == fam][tis], W["estimate"][kind["estimate"] == fam][tis]
        s1 = s1.loc[s0.index.intersection(s1.index)]
        d = (np.abs(_log(s1) - _log(s0.loc[s1.index]))).median(axis=1)
        inv.append(dict(family=fam, median_abs_log_ratio=float(d.median()), n_sets=len(d), n_tissues=len(tis)))
    inv = pd.DataFrame(inv)
    inv["pass"] = (inv.family.eq("clock") & (inv.median_abs_log_ratio <= INV_MAX)).astype(object)
    inv.loc[inv.family != "clock", "pass"] = None
    inv.to_csv(b2_dir("none", a.check, a.scramble).parent / f"b2_invariance{_sfx(a)}.csv", index=False)
    # (ii) specificity
    rng = np.random.default_rng(SEED)
    rows, per = [], []
    for m in MODES:
        for fam in ("matched", "responsive"):
            sets = W[m][kind[m] == fam][tis]
            med, q95 = sets.median(), sets.quantile(0.95)
            lr = (_log(clock[m][tis]) - _log(med)).rename("log_ratio")
            above = clock[m][tis] > q95
            boot = [np.median(lr.to_numpy()[rng.integers(0, len(lr), len(lr))]) for _ in range(N_BOOT)]
            lo, hi = np.percentile(boot, [5, 95])
            n_above = int(above.sum())
            rows.append(dict(mode=MODES[m], family=fam, n_tissues=len(tis), n_sets=len(sets), median_log_ratio=float(lr.median()),
                             ci90_lo=float(lo), ci90_hi=float(hi), n_above_q95=n_above,
                             interval_passes=bool(lo > 0 and lr.median() > 0), count_passes=n_above >= MIN_ABOVE,
                             n_clock_S0=int((clock[m][tis] == 0).sum()), n_companion_S0=int((sets == 0).sum().sum())))
            per.append(pd.DataFrame(dict(mode=MODES[m], family=fam, tissue=tis, clock_S=clock[m][tis].to_numpy(),
                                         companion_median_S=med.to_numpy(), companion_q95_S=q95.to_numpy(),
                                         log_ratio=lr.to_numpy(), above_q95=above.to_numpy())))
    R = pd.DataFrame(rows)
    R["family_passes"] = R.interval_passes & R.count_passes
    inv_ok = bool(inv[inv.family == "clock"]["pass"].iloc[0])
    mat = R[R.family == "matched"].family_passes
    R["b2_robust"] = inv_ok and bool(mat.all())  # (a) on the matched family under both modes; responsive reported only
    base = b2_dir("none", a.check, a.scramble).parent
    R.to_csv(base / f"b2_summary{_sfx(a)}.csv", index=False)
    pd.concat(per).to_csv(base / f"b2_per_tissue{_sfx(a)}.csv", index=False)
    print(inv.to_string(index=False), R.to_string(index=False), sep="\n")


def _sfx(a):
    return "_scrambled_check" if a.scramble else "_check" if a.check else ""


def stub(name):
    def f(a):
        raise NotImplementedError(f"A463c claim {name}: not implemented yet")
    return f


import a463c_sc as SC  # noqa: E402  (single-cell claims a423, a388)

CLAIMS = {"b2": (b2_run, b2_summary), "a423": (SC.a423_run, SC.a423_summary), "a388": (SC.a388_run, SC.a388_summary),
          "b3cal": (stub("b3cal"), stub("b3cal"))}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--claim", choices=list(CLAIMS), required=True)
    ap.add_argument("--extra-poisson", choices=list(MODES), default="none")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true", help="3 sets per family (code check)")
    ap.add_argument("--scramble", action="store_true", help="code check only: counts permuted within compartment")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args(argv)
    CLAIMS[a.claim][1 if a.summary else 0](a)


if __name__ == "__main__":
    main()
