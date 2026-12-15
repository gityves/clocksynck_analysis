"""A499: do the cancer cells' clock states cover the whole circadian cycle across patients, while the host cells of the
same tumours (sampled in surgical hours) cover only a daytime arc?

Statistic (isotropy of the clock-gene covariance, free of each gene's own patient-level variation):
  per unit and cancer, clock-gene log expression of the two A486 half pseudobulks, residualised on strata, with the first
  principal component of non-clock expression removed (A498 post hoc E); cross-half covariance C_ij = (yA_i.yB_j +
  yB_i.yA_j) / 2n over gene pairs i != j only.  For a clock state with 2 x 2 covariance [[p, q], [q, s]],
      C_ij = a_i a_j [alpha cos(psi_i - psi_j) + beta cos(psi_i + psi_j) + gamma sin(psi_i + psi_j)],
  alpha = (p + s) / 2, beta + i gamma = ((p - s) / 2) + i q   (a, psi: the 14-gene GTEx waveform).
  Weighted least squares over the 91 pairs (weights 1 / (v_i v_j), v: each gene's variance); pooled over cancers (patient weights, beta + i gamma pooled as a complex number:
  the frame is clock time, so a common daytime arc adds up and random tumour phases cancel).
  iota = |beta + i gamma| / alpha = (lambda_1 - lambda_2) / (lambda_1 + lambda_2): 0 full circle, 1 a line; a uniform
  10-h arc gives 0.80 and a 12-h arc 0.68 before noise.
Groups: cancer cells (A488 units, 14 cancers); host = tumour fibroblasts (A486, 10 cancers) and endothelial cells (14
cancers), each unit-cancer a pooled term.  Bootstrap of patients within unit-cancer, groups independent (overlapping
patients make this conservative); one-sided z = estimate / robust (MAD) bootstrap SD (iota is a ratio with heavy
bootstrap tails), against critical values calibrated on the null simulations (`summarise`).

  power  simulation: real halves whose clock genes are permuted across patients within stratum (A486 `background`),
         plus a shared clock injected by `thin_clock` (circle, or a uniform arc of clock time 8-18 h or 6-18 h), with
         one amplitude per unit calibrated to the observed A486 C_x (full circle; arcs keep it).                                  -> output/power/
  score  H499.1, H499.2, secondaries.                                                             -> output/score/
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A498_follower_genes/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a498 as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402

S, BASE, M = A.R.S, A.BASE, A.M
OUT = HERE.parents[1] / "output"
SEED = 499
H = 12 / np.pi
K_PC = 1  # principal components of non-clock expression removed (primary)
N_BOOT = 2000
N_REP, N_BOOT_PW = 200, 500
ARCS = {"circle": None, "arc10": (8.0, 18.0), "arc12": (6.0, 18.0)}  # clock-time hours
SCENARIOS = [("circle", "arc10"), ("arc10", "arc10"), ("circle", "circle"), ("arc12", "arc10")]  # (cancer, host)
log = A.log

I, J = np.triu_indices(len(BASE.genes), 1)
_a, _p = np.asarray(BASE.amp), np.asarray(BASE.psi)
DESIGN = (_a[I] * _a[J])[:, None] * np.column_stack([np.cos(_p[I] - _p[J]), np.cos(_p[I] + _p[J]), np.sin(_p[I] + _p[J])])


# ---- statistic -----------------------------------------------------------------------------------------------------------

def moments(yA, yB):
    """(alpha, beta + i gamma) of one unit-cancer from cross-half clock-gene covariance over gene pairs i != j."""
    yA, yB = yA - yA.mean(0), yB - yB.mean(0)
    C = (yA.T @ yB + yB.T @ yA) / (2 * len(yA))
    v = (np.mean(yA ** 2, 0) + np.mean(yB ** 2, 0)) / 2
    sw = 1 / np.sqrt(v[I] * v[J])  # pair noise ~ v_i v_j / n: inverse-variance weights
    a, b, g = np.linalg.lstsq(DESIGN * sw[:, None], C[I, J] * sw, rcond=None)[0]
    return a, b + 1j * g


def pooled(mom, w):
    w = np.asarray(w, float) / np.sum(w)
    al = np.sum(w * np.array([m[0] for m in mom]))
    mu = np.sum(w * np.array([m[1] for m in mom]))
    return dict(alpha=al, mu=mu, iota=abs(mu) / al if al > 0 else np.nan)


def rsd(x):
    """Robust bootstrap SD (1.4826 MAD): the ratio iota has heavy bootstrap tails when a resample's alpha nears 0."""
    x = np.asarray(x)[np.isfinite(x)]
    return 1.4826 * np.median(abs(x - np.median(x)))


def boot(units, n_boot, rng):
    """units: list of (yA, yB); (n_boot,) pooled iota and alpha with patients resampled within cancer."""
    w = [len(y[0]) for y in units]
    io, al = np.empty(n_boot), np.empty(n_boot)
    for b in range(n_boot):
        mom = []
        for yA, yB in units:
            ix = rng.integers(0, len(yA), len(yA))
            mom.append(moments(yA[ix], yB[ix]))
        p = pooled(mom, w)
        io[b], al[b] = p["iota"], p["alpha"]
    return io, al


# ---- data ----------------------------------------------------------------------------------------------------------------

def pc_projector(h, k):
    """Hat matrix of the first k principal components of standardised non-clock expression (halves summed)."""
    if k == 0:
        return np.zeros((h.n, h.n))
    cA, cB = h.counts(A.universe(h))
    yS = h.R @ np.log((cA + cB + 0.5) / (h.dA + h.dB)[:, None])
    yS = (yS - yS.mean(0)) / (yS.std(0) + 1e-9)
    Z = np.linalg.svd(yS, full_matrices=False)[0][:, :k]
    return Z @ np.linalg.pinv(Z)


def load_units():
    """{unit: {cancer: (Halves, host f or None)}} for cancer (A488 rule), fibroblast and endothelial (A486 rule)."""
    halves, host = M.load_halves()
    U = {"cancer": {c: (h, host[c]) for c, h in halves.items()}}
    for unit in ("fibroblast", "endothelial"):
        U[unit] = {c: (S.Halves(G), None) for c, G in S.load(unit).items()}
    return U


def prepared(h, Hm, cA=None, cB=None, f=None):
    yA, yB = h.y(*(h.counts(BASE.genes) if cA is None else (cA, cB)))
    yA, yB = yA - Hm @ yA, yB - Hm @ yB
    if f is not None:  # secondary: genes residualised on the host state (Re f, Im f)
        yA, yB = A.rres(yA, f), A.rres(yB, f)
    return yA, yB


# ---- power ---------------------------------------------------------------------------------------------------------------

def states(shape, n, rng):
    if ARCS[shape] is None:
        th = rng.uniform(0, 2 * np.pi, n)
    else:
        lo, hi = ARCS[shape]
        th = rng.uniform(lo, hi, n) / H
    return np.column_stack([np.cos(th), np.sin(th)])


_W: dict = {}
GROUPS: dict = {}


def groups(U):
    """Cancer group: cancer-cell units; host group: fibroblast and endothelial units of the same tumour cohorts."""
    return {"cancer": [("cancer", c) for c in sorted(U["cancer"])],
            "host": [(u, c) for u in ("fibroblast", "endothelial") for c in sorted(U[u])]}


def simulate(h, Hm, shape, r, rng):
    bA, bB = S.background(h, rng)
    st = r * states(shape, h.n, rng)
    return prepared(h, Hm, thin_clock(bA, BASE.X, st, rng), thin_clock(bB, BASE.X, st, rng))


def sim_task(t):
    si, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    row = dict(scenario=si, cancer_shape=SCENARIOS[si][0], host_shape=SCENARIOS[si][1], rep=rep)
    res = {}
    for grp, shape in (("cancer", SCENARIOS[si][0]), ("host", SCENARIOS[si][1])):
        units = []
        for k, (unit, c) in enumerate(GROUPS[grp]):
            if c not in _W["U"][unit]:
                continue
            h = _W["U"][unit][c][0]
            rng = np.random.default_rng([SEED, 1, si, rep, k, len(unit)])
            units.append(simulate(h, _W["Hm"][unit][c], shape, _W["r1"][unit], rng))
        p = pooled([moments(*u) for u in units], [len(u[0]) for u in units])
        io, al = boot(units, N_BOOT_PW, np.random.default_rng([SEED, 2, si, rep, len(grp)]))
        res[grp] = (p, io, al)
        row[f"iota_{grp}"], row[f"alpha_{grp}"], row[f"rsd_{grp}"] = p["iota"], p["alpha"], rsd(io)
        row[f"gate_{grp}"] = bool(np.quantile(al, 0.05) > 0)
    row["diff"] = row["iota_host"] - row["iota_cancer"]
    row["z1"] = row["diff"] / rsd(res["host"][1] - res["cancer"][1])
    return row


R_GRID = (0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0)


def calibrate(U, Hms):
    """Per unit: one full-circle amplitude r (common to its cancers) whose pooled A486 C_x (no PC removed, as A486)
    is closest to the observed one (3 simulations per grid value).  Arcs keep the same r: a host clock that really is
    an arc has a larger r than this, so the host side is conservative."""
    r1, rows = {}, []
    zero = {u: {c: np.zeros((h.n, h.n)) for c, (h, _) in U[u].items()} for u in U}
    for unit in ("cancer", "fibroblast", "endothelial"):
        cl = sorted(U[unit])
        w = [U[unit][c][0].n for c in cl]
        obs = np.average([S.c_cross(*prepared(U[unit][c][0], zero[unit][c]), BASE) for c in cl], weights=w)
        best = None
        for r in R_GRID:
            v = np.mean([np.average([S.c_cross(*simulate(U[unit][c][0], zero[unit][c], "circle", r,
                                                         np.random.default_rng([SEED, 0, k, j, int(r * 100)])), BASE)
                                     for k, c in enumerate(cl)], weights=w) for j in range(3)])
            rows.append(dict(unit=unit, r=r, C_x_sim=v, C_x_obs=obs))
            if best is None or abs(v - obs) < best[1]:
                best = (r, abs(v - obs))
        r1[unit] = best[0]
    return r1, pd.DataFrame(rows)


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    U = load_units()
    Hms = {u: {c: pc_projector(h, K_PC) for c, (h, _) in U[u].items()} for u in U}
    r1, cal = calibrate(U, Hms)
    cal.to_csv(out / "calibration.csv", index=False)
    log("amplitudes", r1)
    _W.update(U=U, Hm=Hms, r1=r1)
    GROUPS.update(groups(U))
    tasks = [(si, rep) for si in range(len(SCENARIOS)) for rep in range(args.reps)]
    rows, t0 = [], time.time()
    with Pool(args.jobs) as pool:
        for i, row in enumerate(pool.imap_unordered(sim_task, tasks)):
            rows.append(row)
            if (i + 1) % 50 == 0:
                log(f"{i + 1}/{len(tasks)} {time.time() - t0:.0f}s")
    D = pd.DataFrame(rows).sort_values(["scenario", "rep"])
    D.to_csv(out / "simulations.csv", index=False)
    summarise(D, out)


def summarise(D, out):
    """H499.2 reference (median cancer iota under a 12-h arc) and simulation-calibrated critical values: the robust z
    is anti-conservative under arcs (alpha small, ratio unstable), so each critical value is the larger 95th percentile
    of its z under the two null scenarios (cancer arc 10 h or 12 h, host arc 10 h)."""
    ref = float(D[D.cancer_shape == "arc12"].iota_cancer.median())
    D = D.assign(z2=(ref - D.iota_cancer) / D.rsd_cancer)
    nul = D[D.cancer_shape.isin(["arc10", "arc12"]) & (D.host_shape == "arc10")]
    c1 = float(nul.groupby("cancer_shape").z1.quantile(0.95).max())
    c2 = float(nul.groupby("cancer_shape").z2.quantile(0.95).max())
    D["pass1"] = D.gate_cancer & D.gate_host & (D.z1 > c1)
    D["pass2"] = D.gate_cancer & (D.z2 > c2)
    s = D.groupby(["cancer_shape", "host_shape"]).agg(
        iota_cancer=("iota_cancer", "median"), iota_host=("iota_host", "median"), rsd_cancer=("rsd_cancer", "median"),
        rsd_host=("rsd_host", "median"), pass1=("pass1", "mean"), pass2=("pass2", "mean"),
        gate_cancer=("gate_cancer", "mean"), gate_host=("gate_host", "mean")).reset_index()
    s["iota_ref_arc12"], s["crit_z1"], s["crit_z2"] = ref, c1, c2
    s.to_csv(out / "power.csv", index=False)
    print(s.round(3).to_string(index=False))


# ---- score ---------------------------------------------------------------------------------------------------------------

def stage_score(args):
    out = OUT / "score"
    out.mkdir(parents=True, exist_ok=True)
    U = load_units()
    G = groups(U)
    G["fibroblast"] = [x for x in G["host"] if x[0] == "fibroblast"]
    G["endothelial"] = [x for x in G["host"] if x[0] == "endothelial"]
    pw = pd.read_csv(OUT / "power/power.csv").iloc[0]
    ref, c1, c2 = float(pw.iota_ref_arc12), float(pw.crit_z1), float(pw.crit_z2)
    variants = [("cancer", K_PC, False), ("host", K_PC, False), ("cancer", K_PC, True), ("fibroblast", K_PC, False),
                ("endothelial", K_PC, False)] + [(g, k, False) for g in ("cancer", "host") for k in (0, 3)]
    rows, per, B = [], [], {}
    for vi, (grp, k, partial) in enumerate(variants):
        units, w = [], []
        for unit, c in G[grp]:
            h, f = U[unit][c]
            y = prepared(h, pc_projector(h, k), f=f if partial else None)
            m = moments(*y)
            per.append(dict(group=grp, unit=unit, pcs=k, partial=partial, cancer=c, patients=h.n, alpha=m[0],
                            mu_abs=abs(m[1]), iota=abs(m[1]) / m[0] if m[0] > 0 else np.nan,
                            axis_h=(np.angle(m[1]) / 2 * H) % 12))
            units.append(y)
            w.append(h.n)
        p = pooled([moments(*u) for u in units], w)
        io, al = boot(units, N_BOOT, np.random.default_rng([SEED, 9, vi]))
        B[(grp, k, partial)] = io
        rows.append(dict(group=grp, pcs=k, partial=partial, units=len(units), patients=sum(w), alpha=p["alpha"],
                         alpha_lo95=np.quantile(al, 0.05), iota=p["iota"], iota_rsd=rsd(io),
                         axis_h=(np.angle(p["mu"]) / 2 * H) % 12))
    R = pd.DataFrame(rows)
    o = R.set_index(["group", "pcs", "partial"])
    T = []
    for host, k, partial in [("host", K_PC, False), ("host", K_PC, True), ("fibroblast", K_PC, False),
                             ("endothelial", K_PC, False), ("host", 0, False), ("host", 3, False)]:
        diff = o.loc[(host, k, False), "iota"] - o.loc[("cancer", k, partial), "iota"]
        z = diff / rsd(B[(host, k, False)] - B[("cancer", k, partial)])
        gates = bool(o.loc[(host, k, False), "alpha_lo95"] > 0 and o.loc[("cancer", k, partial), "alpha_lo95"] > 0)
        T.append(dict(test="H499.1" if (host, k, partial) == ("host", K_PC, False) else "secondary", host=host, pcs=k,
                      cancer_partial=partial, value=diff, z=z, gates=gates, **{"pass": gates and z > c1}))
    c0 = o.loc[("cancer", K_PC, False)]
    z2 = (ref - c0.iota) / c0.iota_rsd
    T.append(dict(test="H499.2", host="", pcs=K_PC, cancer_partial=False, value=c0.iota, z=z2, gates=bool(c0.alpha_lo95 > 0),
                  ref=ref, **{"pass": bool(c0.alpha_lo95 > 0 and z2 > c2)}))
    T = pd.DataFrame(T)
    R.to_csv(out / "groups.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    T.to_csv(out / "tests.csv", index=False)
    print(R.round(3).to_string(index=False))
    print(T.round(4).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--reps", type=int, default=N_REP)
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(1)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
