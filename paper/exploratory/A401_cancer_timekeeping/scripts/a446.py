"""A446 (registered in paper/docs/registered_experiments.md, "A446"): is the cancer cells' clock-shaped variation two-dimensional
(a running clock seen at spread phases) or one axis?  The A441 per-cancer clock-plane improperness iota (`power_a340.iota`) of
the cancer-cell pseudobulks is calibrated against references at the same design.

  power  per cancer, N draws (seed [446, k, j]): clock genes permuted across patients within stratum, then
         (N) nothing added;
         (R) uniform-phase clock, radius sqrt(psi) (A441 D-psi1, psi of `a441/power/psi_used.csv`), Poisson-thinned;
         (L) the same draws, every added clock state delta_i = sqrt(2) r cos(phi_i) u on one random unit clock-plane direction u
             (sqrt(2) keeps the total added variance equal to (R): E|r e^{i phi}|^2 = r^2 = E(2 r^2 cos^2 phi));
         and the same R / L at radius 0.75 (descriptive; N does not depend on the radius).
         Pooled references: draw j of every cancer, patient weights. decision.csv: decidable = pooled q95(R) < pooled q05(L).
  score  pooled observed iota (patient-weighted mean of the per-cancer A441 iota, reproduced here) against the references;
         run only if decidable.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a446.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from argparse import Namespace
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "exploratory/A340_fetal_geometry/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a441 as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from power_a340 import iota  # noqa: E402

OUT = A.U.OUT / "a446"
BASE = A.BASE
SEED = 446
N_DRAW = 1000
RADII = ("psi", 0.75)
KINDS = ("R", "L", "N")
_S = {}


def obs_iota(u: A.Unit) -> float:
    Z = pd.get_dummies(pd.Series(u.stratum), drop_first=True).to_numpy(float).reshape(u.n, -1)
    return float(iota(u.counts(BASE.genes), u.depth, Z, BASE, u.G.donor.str.split("|").str[0].to_numpy()))


def draw_iotas(u: A.Unit, psi: float, rng) -> dict:
    """iota of N, R, L at both radii for one draw (shared permutation, phases and direction)."""
    frac = u.counts(BASE.genes) / u.depth[:, None]
    G = frac.shape[1]
    pos = np.argsort(u.codes[:, None] + rng.random((u.n, G)), axis=0)
    idx = np.empty_like(pos)
    idx[u.base] = pos
    perm = np.round(frac[idx, np.arange(G)] * u.depth[:, None])
    phi = rng.uniform(0, 2 * np.pi, u.n)
    ang = rng.uniform(0, 2 * np.pi)
    uvec = np.array([np.cos(ang), np.sin(ang)])
    seeds = rng.integers(0, 2 ** 31, 4)
    Z = pd.get_dummies(pd.Series(u.stratum), drop_first=True).to_numpy(float).reshape(u.n, -1)
    grp = u.G.donor.str.split("|").str[0].to_numpy()

    def f(counts):
        return float(iota(counts, u.depth, Z, BASE, grp))

    out = {("N", "psi"): f(perm), ("N", 0.75): f(perm)}
    for i, r0 in enumerate((np.sqrt(psi), 0.75)):
        key = "psi" if i == 0 else 0.75
        dR = r0 * np.column_stack([np.cos(phi), np.sin(phi)])
        dL = np.sqrt(2) * r0 * np.outer(np.cos(phi), uvec)
        out[("R", key)] = f(thin_clock(perm, BASE.X, dR, np.random.default_rng(seeds[2 * i])))
        out[("L", key)] = f(thin_clock(perm, BASE.X, dL, np.random.default_rng(seeds[2 * i + 1])))
    return out


def task(j):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rows = []
    for k, c in enumerate(_S["cancers"]):
        v = draw_iotas(_S["units"][c], _S["psi"][c], np.random.default_rng([SEED, _S["kidx"][c], j]))
        rows += [dict(cancer=c, draw=j, kind=kd, radius=str(r), iota=x) for (kd, r), x in v.items()]
    return rows


def setup(args):
    units, _ = A.load_units(Namespace(smoke=False))
    P = pd.read_csv(A.OUT / "power" / "patients.csv")
    cancers = sorted(P[P.enters_cancer_cells].cancer)
    psi = pd.read_csv(A.OUT / "power" / "psi_used.csv").set_index("cancer").psi.to_dict()
    kidx = {c: i for i, c in enumerate(sorted(units))}  # as A441: index in the sorted list of all cancers
    if args.only:
        cancers = [c for c in cancers if c in args.only]
    uu = {c: A.Unit(units[c]["mal"]) for c in cancers}
    return cancers, uu, psi, kidx


def reproduce(cancers, uu) -> pd.DataFrame:
    g = pd.read_csv(A.OUT / "score" / "geometry.csv").set_index("cancer")
    o = pd.DataFrame([dict(cancer=c, n=uu[c].n, iota=obs_iota(uu[c])) for c in cancers]).set_index("cancer")
    o["iota_a441"] = g.loc[o.index, "iota"]
    o["abs_diff"] = (o.iota - o.iota_a441).abs()
    A.log("reproduction of A441 geometry.csv\n" + o.round(6).to_string())
    assert (o.abs_diff < 5e-6).all(), "A441 iota NOT reproduced"
    return o


def quant(df, by):
    q = df.groupby(by).iota.quantile([.05, .5, .95]).unstack().rename(columns={.05: "q05", .5: "q50", .95: "q95"})
    return q.reset_index()


def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cancers, uu, psi, kidx = setup(args)
    o = reproduce(cancers, uu)
    o.to_csv(out / "reproduction.csv")
    A.log("reproduction check: MATCHED")
    _S.update(cancers=cancers, units=uu, psi=psi, kidx=kidx)
    n = args.draws or N_DRAW
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(task, range(n), chunksize=1)):
            res += r
            if (i + 1) % 10 == 0 or i + 1 == n:
                A.log(f"draws {i + 1}/{n} ({(time.time() - t0) / 60:.1f} min)")
    D = pd.DataFrame(res)
    D.to_csv(out / "draws.csv.gz", index=False)
    w = pd.Series({c: uu[c].n for c in cancers}, dtype=float)
    pooled = (D.assign(w=D.cancer.map(w), wi=lambda d: d.iota * d.w).groupby(["draw", "kind", "radius"])
              .agg(wi=("wi", "sum"), w=("w", "sum")).reset_index())
    pooled["iota"], pooled["cancer"] = pooled.wi / pooled.w, "pooled"
    allD = pd.concat([D, pooled[["cancer", "draw", "kind", "radius", "iota"]]], ignore_index=True)
    R = quant(allD, ["cancer", "kind", "radius"]).rename(columns={"radius": "radius"})
    R["radius_label"] = R.radius.map({"psi": "sqrt(psi) (primary)", "0.75": "0.75 (descriptive)"})
    R["n_draws"] = n
    R.to_csv(out / "references.csv", index=False)
    pr = R[R.cancer == "pooled"].set_index(["radius", "kind"])
    rows = []
    for rd in ("psi", "0.75"):
        a, b = pr.loc[(rd, "R"), "q95"], pr.loc[(rd, "L"), "q05"]
        rows.append(dict(radius=rd, role="primary" if rd == "psi" else "descriptive", pooled_q95_R=a, pooled_q05_L=b,
                         decidable=bool(a < b), n_cancers=len(cancers), patients=int(w.sum()), n_draws=n))
    dec = pd.DataFrame(rows)
    dec.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    A.log("pooled references\n" + R[R.cancer == "pooled"].round(4).to_string(index=False) + "\ndecision\n" + dec.round(4).to_string(index=False))
    A.log(f"done {(time.time() - t0) / 60:.1f} min")


def stage_score(args):
    dec = pd.read_csv(OUT / "power" / "decision.csv").set_index("radius")
    if not bool(dec.loc["psi", "decidable"]):
        A.log("NOT DECIDABLE: pooled q95(R) >= pooled q05(L); score not run")
        return
    out = OUT / "score"
    out.mkdir(parents=True, exist_ok=True)
    cancers, uu, _, _ = setup(args)
    o = reproduce(cancers, uu)
    D = pd.read_csv(OUT / "power" / "draws.csv.gz")
    D["radius"] = D.radius.astype(str)
    w = o.n.astype(float)
    obs = float((o.iota * w).sum() / w.sum())
    R = pd.read_csv(OUT / "power" / "references.csv")
    R["radius"] = R.radius.astype(str)
    R = R[R.cancer == "pooled"].set_index(["radius", "kind"])
    rows = []
    pool_d = D.assign(wi=lambda d: d.iota * d.cancer.map(w)).groupby(["draw", "kind", "radius"]).wi.sum().div(w.sum()).rename("iota").reset_index()
    for rd in ("psi", "0.75"):
        q = {k: R.loc[(rd, k)] for k in KINDS}
        pc = {k: float(100 * (pool_d[(pool_d.kind == k) & (pool_d.radius == rd)].iota < obs).mean()) for k in KINDS}
        rows.append(dict(hypothesis="H446.1" if rd == "psi" else "descriptive (s=0.75)", radius=rd, pooled_iota=obs,
                         q05_L=q["L"].q05, q05_R=q["R"].q05, q95_R=q["R"].q95, q05_N=q["N"].q05, q95_N=q["N"].q95,
                         pass_below_q05_L=bool(obs < q["L"].q05), inside_R=bool(q["R"].q05 <= obs <= q["R"].q95),
                         above_q95_R=bool(obs > q["R"].q95), inside_L=bool(q["L"].q05 <= obs <= q["L"].q95),
                         inside_N=bool(q["N"].q05 <= obs <= q["N"].q95),
                         pct_R=pc["R"], pct_L=pc["L"], pct_N=pc["N"], n_cancers=len(cancers), patients=int(w.sum())))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    per = []
    for c in cancers:
        for rd in ("psi", "0.75"):
            d = {k: D[(D.cancer == c) & (D.kind == k) & (D.radius == rd)].iota for k in KINDS}
            per.append(dict(cancer=c, n=int(o.loc[c, "n"]), radius=rd, iota=o.loc[c, "iota"],
                            **{f"pct_{k}": float(100 * (d[k] < o.loc[c, "iota"]).mean()) for k in KINDS},
                            **{f"q05_{k}": float(d[k].quantile(.05)) for k in KINDS}, **{f"q95_{k}": float(d[k].quantile(.95)) for k in KINDS}))
    Pc = pd.DataFrame(per)
    Pc.to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    A.log("tests\n" + T.round(4).T.to_string() + "\nper cancer\n" + Pc.round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--draws", type=int, default=None)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--smoke", action="store_true", help="output to power_smoke (use with --draws and --only)")
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
