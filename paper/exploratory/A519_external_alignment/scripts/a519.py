"""A519: is the whole body shifted against external time in type 2 diabetes? Registered in
docs/registered_experiments.md (A519).

GTEx fast deaths of A234: Δ = body host phase − time of death (`compute_a234.deltas`, H234.1 series; brain H234.3 series
descriptive). T2D cases vs A164-matched controls (`matched_label.match_ratio`); δ maximises
Σ_sets |Σ_{d in set} exp(i (Δ_d − δ x_d))| (x = 1 case); null: case label permuted within matched set.

    python a519.py --stage power [--jobs 4]   null SD, MDE, counts            -> output/power.csv
    python a519.py --stage score [--jobs 4]   δ, p, D-check, balance, descriptive -> output/score_*.csv
Controlled access: times of death, exact age, T2D and BMI stay in memory; only aggregates are written.
"""
from __future__ import annotations

import sys
import zlib
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP / "A234_internal_time_age" / "scripts"))
sys.path.insert(0, str(EXP / "A231_age_coupling" / "scripts"))
import compute_a234 as A  # noqa: E402
import matched_label as ML  # noqa: E402
from clocksync import stats as CS  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import cli  # noqa: E402

W = 2 * np.pi / 24
GRID = np.round(np.arange(-6, 6.0001, 0.05), 4)
N_PERM = 10_000
DESIGNS = {"t2d": (lambda q: (q.t2d == 1, q.t2d == 0), ML.match_ratio),
           "obesity": (lambda q: ((q.bmi >= 30) & (q.t2d == 0), (q.bmi >= 18.5) & (q.bmi < 25) & (q.t2d == 0)),
                       partial(ML.match_ratio, ratio=1))}
BALANCE = ("age", "bmi", "ischaemic_h", "hardy", "male")


def seed_of(*parts) -> int:
    return zlib.crc32("|".join(map(str, parts)).encode()) % (2 ** 31)


def _obj(delta, z, x, codes, ncode):
    e = z * np.exp(-1j * W * np.multiply.outer(delta, x))
    tot = np.zeros(e.shape[:-1] + (ncode,), complex)
    for k in range(ncode):
        tot[..., k] = e[..., codes == k].sum(-1)
    return np.abs(tot).sum(-1)


def shift(d_h, x, codes) -> float:
    """δ (h): profile estimator with matched sets as strata; x = 1 case, 0 control."""
    _, codes = np.unique(codes, return_inverse=True)
    n, z, x = codes.max() + 1, np.exp(1j * W * np.asarray(d_h, float)), np.asarray(x, float)
    g = GRID[int(np.argmax(_obj(GRID, z, x, codes, n)))]
    r = minimize_scalar(lambda b: -_obj(np.array([b]), z, x, codes, n)[0], bounds=(g - .05, g + .05),
                        method="bounded", options={"xatol": 1e-4})
    return float(r.x)


def _null_chunk(d_h, x, codes, n, seed):
    limit_threads(1)
    rng = np.random.default_rng(seed)
    idx = [np.flatnonzero(codes == c) for c in np.unique(codes)]
    out = np.empty(n)
    for k in range(n):
        xx = np.array(x, float)
        for i in idx:
            xx[i] = xx[rng.permutation(i)]
        out[k] = shift(d_h, xx, codes)
    return out


def null_of(d_h, x, codes, n, jobs, seed):
    parts = Parallel(n_jobs=jobs)(delayed(_null_chunk)(d_h, x, codes, len(c), seed + j)
                                  for j, c in enumerate(np.array_split(np.arange(n), max(jobs, 1))))
    return np.concatenate(parts)


def data():
    pbs, donors = A.load()
    dl, fl = A.deltas(pbs, donors)
    q = donors[["hardy", "male", "ischaemic_h"]].join(ML.protected()).dropna(subset=["age"])
    return dl, fl, donors, q


def design(name, d: pd.Series, q: pd.DataFrame, keep=None):
    """Matched sets among donors with Δ: (Δ values, x, set codes, case ids, control ids)."""
    qq = q.loc[q.index.intersection(d.index)]
    if keep is not None:
        qq = qq[keep(qq)]
    pools, match = DESIGNS[name]
    cas, con = pools(qq)
    sets = match(qq, cas.fillna(False), con.fillna(False))
    ids, x, codes = [], [], []
    for j, s in enumerate(sets):
        ids += s
        x += [1] + [0] * (len(s) - 1)
        codes += [j] * len(s)
    return d.loc[ids].to_numpy(float), np.array(x), np.array(codes), [s[0] for s in sets], [y for s in sets for y in s[1:]]


def power(jobs):
    dl, fl, donors, q = data()
    rows = []
    for name in DESIGNS:
        for host, t in (("body", "H234.1"), ("brain", "H234.3")):
            dh, x, codes, ca, co = design(name, dl[t], q)
            null = null_of(dh, x, codes, N_PERM if (name, host) == ("t2d", "body") else 2000, jobs,
                           seed_of("A519", name, host))
            sd = float(null.std())
            rows.append(dict(design=name, host=host, n_sets=int(codes.max() + 1), n_cases=len(ca), n_controls=len(co),
                             null_sd_h=sd, mde_80_h=2.80 * sd, decidable=2.80 * sd <= 1.0,
                             equivalence_reachable=1.645 * sd < 1.0))
    p = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.round(3).to_string(index=False))


def smd(a, b):
    a, b = pd.to_numeric(a, errors="coerce").dropna(), pd.to_numeric(b, errors="coerce").dropna()
    s = np.sqrt((a.var() + b.var()) / 2)
    return float((a.mean() - b.mean()) / s) if s > 0 else 0.0


def score(jobs):
    if not (OUT / "power.csv").exists():
        raise SystemExit("power note first")
    dl, fl, donors, q = data()
    rows, chk, bal = [], [], []
    variants = [("t2d", "body", "H234.1", None, "primary"), ("t2d", "brain", "H234.3", None, "descriptive"),
                ("t2d", "body", "H234.1", lambda z: z.hardy == 2, "descriptive: Hardy 2 only"),
                ("obesity", "body", "H234.1", None, "descriptive"), ("obesity", "brain", "H234.3", None, "descriptive")]
    for name, host, t, keep, role in variants:
        dh, x, codes, ca, co = design(name, dl[t], q, keep)
        est = shift(dh, x, codes)
        n_perm = N_PERM if role == "primary" else 2000
        null = null_of(dh, x, codes, n_perm, jobs, seed_of("A519", name, host, role))
        sd = float(null.std())
        p = float((1 + np.sum(np.abs(null) >= abs(est))) / (1 + n_perm))
        rows.append(dict(design=name, host=host, role=role, n_sets=int(codes.max() + 1), n_cases=len(ca),
                         n_controls=len(co), delta_h=est, null_sd_h=sd, p_two_sided=p, lo90_h=est - 1.645 * sd,
                         hi90_h=est + 1.645 * sd, equivalent_1h=bool(abs(est) + 1.645 * sd < 1.0)))
        if role == "primary" or (name == "obesity" and host == "body"):
            tod = donors.tod
            for arm, ids in (("cases", ca), ("controls", co)):
                v = dl[t].loc[ids] + tod.loc[ids]  # oriented host phase of the arm
                chk.append(dict(design=name, host=host, arm=arm, n=len(ids),
                                fisher_lee_tod=float(CS.fisher_lee(W * v.to_numpy(), W * tod.loc[ids].to_numpy()))))
            for v in BALANCE:
                bal.append(dict(design=name, host=host, variable=v, smd_after=smd(q.loc[ca, v], q.loc[co, v])))
    R = pd.DataFrame(rows)
    R["H519_1"] = np.where(R.role == "primary", np.where(R.p_two_sided < 0.05, "PASS", "FAIL"), "")
    R.to_csv(OUT / "score_tests.csv", index=False)
    pd.DataFrame(chk).to_csv(OUT / "score_dcheck.csv", index=False)
    pd.DataFrame(bal).to_csv(OUT / "score_balance.csv", index=False)
    print(R.round(3).to_string(index=False), "\n", pd.DataFrame(chk).round(3).to_string(index=False), "\n",
          pd.DataFrame(bal).round(3).to_string(index=False))


def main(argv=None):
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    args = ap.parse_args(argv)
    cli.setup(args)
    (power if args.stage == "power" else score)(args.jobs)


if __name__ == "__main__":
    main()
