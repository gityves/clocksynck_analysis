"""A504: stage-2 additions (anchors-only gate, shared-state iota verdict, leave-one-donor-out leverage) and the stage-3
wobble gate (does a compartment's shape distort its readouts against the host?), validated in simulation.

Wobble gate: per compartment, its states s on the host states h (the mean projected state of the other anchors per
shared donor, centred per intercept group), s = z h + w conj(h), fitted as a 2 x 2 map with the host's measurement
noise removed (method of moments); e = |w| / |z| with the target-noise floor of |w|^2 and |z|^2 removed; host
anisotropy rho = |mean h^2| / mean |h|^2 (measurement noise removed). Offset bias bound b = e |rho| (rad,
reported in hours); coupling cap 1 / (1 + e^2). Donor bootstrap: "adequate" if the 95 % upper bounds give b <= 0.5 h
and cap >= 0.9 (half of compass's 1 h offset margin; 1 - its 0.10 coupling margin); "distorted" if w differs from 0
(Wald, bootstrap covariance, p < 0.05) and the point estimates exceed a tolerance; else "undecided".

  s3      wobble-gate simulation        -> output/s3_replicates.csv, s3_cells.csv
  s2      stage-2 simulation            -> output/s2_replicates.csv, s2_cells.csv
  summary H504.1-6                      -> output/tests.csv
  fetal   descriptive fetal reading (after summary)   -> output/fetal.csv
"""
from __future__ import annotations

import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from clocksync import simulate as sim
from clocksync import stages as G
from clocksync._core import host as A
from clocksync.config import limit_threads
from clocksync.dataset import Dataset
from clocksync.waveform import HOURS, gtex, mouse, panel

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
from common.cli import parser  # noqa: E402

OUT = HERE.parent / "output"
ALPHA, B_TOL_H, CAP_TOL = 0.05, 0.5, 0.9
RHO_MAX, E_PLAUSIBLE = 0.5, 0.252  # host anisotropy beyond which w is not estimated; largest e of the plausible panel
ANCHORS = ("A1", "A2", "A3")
TAU, DEPTH, PSI = 0.35, 3e6, 0.05
NS = (40, 70)
WINDOWS = {"day": ((0.0, 24.0), 0.0), "hospital": ((8.0, 18.0), 1.0)}
TRUE_OFFSET_H, TRUE_GAIN = 2.0, 0.8
AMPS = (1.0, 1.5)
ANCHOR_Z = (1.0, 0.7 * np.exp(1j / HOURS), 1.2 * np.exp(-1j / HOURS))  # anchors differ in amplitude and offset (+-1 h)
S3_SHAPES = ("correct", "plausible", "reversed3", "reversed5", "amp5")
S2_SCEN = ("clock", "line", "outlier")
N_BOOT, GATE_PERM, LOO_PERM, IOTA_BOOT = 200, 500, 200, 200


# ---- the wobble gate -------------------------------------------------------------------------------------------
def _map(S, F, Vsum):
    """2 x 2 map B of target states S (n x 2) on host states F (n x 2) with the host's measurement noise removed
    (method of moments: B = S'F (F'F - sum V_f)^-1), its (z, w) and the excess of |z|^2, |w|^2 due to the target's
    noise (OLS sampling variances), and the host anisotropy rho."""
    M = F.T @ F - Vsum
    if np.linalg.eigvalsh(M).min() <= 0:
        return np.nan, np.nan, np.nan, np.nan
    Mi = np.linalg.inv(M)
    B = S.T @ F @ Mi
    res = S - F @ B.T
    Sr = res.T @ res / max(len(S) - 2, 1)
    (a, b), (c, d_) = B
    va, vb, vc, vd = Sr[0, 0] * Mi[0, 0], Sr[0, 0] * Mi[1, 1], Sr[1, 1] * Mi[0, 0], Sr[1, 1] * Mi[1, 1]
    cad, ccb = Sr[0, 1] * Mi[0, 1], Sr[1, 0] * Mi[0, 1]
    z = complex(a + d_, c - b) / 2
    w = complex(a - d_, c + b) / 2
    z2 = abs(z) ** 2 - (va + vd + 2 * cad + vc + vb - 2 * ccb) / 4
    w2 = abs(w) ** 2 - (va + vd - 2 * cad + vc + vb + 2 * ccb) / 4
    f = F[:, 0] + 1j * F[:, 1]
    vz = np.trace(Vsum) / len(F)
    rho = abs(np.mean(f ** 2) - complex(Vsum[0, 0] - Vsum[1, 1], 2 * Vsum[0, 1]) / len(F)) / max(
        np.mean(abs(f) ** 2) - vz, 1e-12)
    e = np.sqrt(max(w2, 0.0) / z2) if z2 > 0 else np.nan
    return e, min(rho, 1.0), z, w


def host_states(d, k: str, anchors) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Per donor shared by k and >= 2 other anchors: k's states, the anchors' mean state and its noise covariance,
    centred within intercept group (compartment | stratum). Each anchor is first aligned to the common frame by its
    conformal coefficient on the mean of the other anchors (amplitude and offset; noise-free in expectation for the
    ratio), so that anchors that differ in amplitude or offset do not count as noise. The noise covariance of the mean
    is estimated from the aligned anchors' disagreement: sum_a (b_a - F)(b_a - F)' / (m (m - 1)) per donor."""
    beta = d.beta.copy()
    for u in np.unique(d.group):
        j = d.group == u
        beta[j] -= beta[j].mean(0)
    use = [a for a in anchors if a != k and np.any(d.compartment == a)]
    c = beta[:, 0] + 1j * beta[:, 1]
    st = {a: pd.Series(c[d.compartment == a], index=d.resection[d.compartment == a]).groupby(level=0).mean()
          for a in use}
    for a in use:  # conformal alignment on the mean of the others
        others = pd.concat([st[o] for o in use if o != a], axis=1).mean(axis=1)
        x = others.reindex(st[a].index).dropna()
        y = st[a].loc[x.index]
        za = np.vdot(x.to_numpy(), y.to_numpy()) / np.vdot(x.to_numpy(), x.to_numpy())
        st[a] = st[a] / za
    A_ = pd.concat(st, axis=1)
    cnt = A_.notna().sum(1)
    A_ = A_[cnt >= 2]
    F = A_.mean(axis=1)
    dev = A_.sub(F, axis=0)
    m = cnt[cnt >= 2].to_numpy(float)
    vxx = (dev.apply(np.real) ** 2).sum(1).to_numpy() / (m * (m - 1))
    vyy = (dev.apply(np.imag) ** 2).sum(1).to_numpy() / (m * (m - 1))
    vxy = (dev.apply(np.real) * dev.apply(np.imag)).sum(1).to_numpy() / (m * (m - 1))
    V = np.stack([np.stack([vxx, vxy], -1), np.stack([vxy, vyy], -1)], -2)
    tk = pd.Series(c[d.compartment == k], index=d.resection[d.compartment == k]).groupby(level=0).mean()
    don = tk.index.intersection(F.index)
    pos = pd.Series(np.arange(len(F)), index=F.index)[don].to_numpy()
    S = np.column_stack([tk.loc[don].to_numpy().real, tk.loc[don].to_numpy().imag])
    Fm = np.column_stack([F.to_numpy().real, F.to_numpy().imag])[pos]
    return S, Fm, V[pos], don.to_numpy()


def wobble_gate(d, k: str, anchors, n_boot: int, rng) -> dict:
    """e, rho, the offset-bias bound (h) and coupling cap, and the verdict for compartment k. Asymmetric:
    "adequate" = equivalence (bootstrap 95 % upper bounds of the bias bound and of e within tolerance);
    "distorted" = w differs from 0 (Wald, bootstrap covariance of w, p < 0.05) and the point estimates exceed
    tolerance; otherwise "undecided" (an unidentified w, e.g. a narrow window, lands here)."""
    from scipy.stats import chi2
    S, F, V, don = host_states(d, k, anchors)
    e, rho, z, w = _map(S, F, V.sum(0))
    bs, ws = [], []
    for _ in range(n_boot):
        i = rng.integers(len(S), size=len(S))
        eb, rb, _, wb = _map(S[i], F[i], V[i].sum(0))
        bs.append((eb, eb * rb * HOURS) if np.isfinite(eb) else (np.inf, np.inf))
        if np.isfinite(eb):
            ws.append((wb.real, wb.imag))
    bs = np.array(bs)
    e_hi, b_hi = float(np.quantile(bs[:, 0], 0.95)), float(np.quantile(bs[:, 1], 0.95))
    e_lo, b_lo = float(np.quantile(bs[:, 0], 0.05)), float(np.quantile(bs[:, 1], 0.05))
    p_w = np.nan
    if np.isfinite(e) and len(ws) > 10:
        C = np.cov(np.array(ws).T)
        v = np.array([w.real, w.imag])
        p_w = float(chi2.sf(v @ np.linalg.pinv(C) @ v, 2))
    b = e * rho * HOURS if np.isfinite(e) else np.nan
    e_tol = np.sqrt(1.0 / CAP_TOL - 1.0)
    if np.isfinite(rho) and rho > RHO_MAX:
        verdict = "design-limited"  # w is aliased into z: the offset bias is bounded by the plausible shapes only
    elif not np.isfinite(e):
        verdict = "undecided"
    elif b_hi <= B_TOL_H and e_hi <= e_tol:
        verdict = "adequate"
    elif e_lo > e_tol or b_lo > B_TOL_H:
        verdict = "distorted"
    else:
        verdict = "undecided"
    return dict(n_shared=len(S), b_design_h=E_PLAUSIBLE * rho * HOURS, e=e, e_lo=e_lo, e_hi=e_hi, rho=rho, b_h=b, b_lo=b_lo, b_hi=b_hi, cap=1.0 / (1.0 + e ** 2),
                cap_lo=1.0 / (1.0 + e_hi ** 2), p_w=p_w, wobble=verdict,
                z_rot_h=float(np.angle(z) * HOURS) if np.isfinite(e) else np.nan)


# ---- shapes ----------------------------------------------------------------------------------------------------
def plausible_shapes() -> list[tuple[str, dict, dict]]:
    """(name, gene_shift_h, gene_gain) of the 31 tolerance shapes (A503): each tissue's common acrophase shift removed
    (amplitude-weighted circular mean), amplitudes rescaled to the global norm."""
    g = gtex()
    out = []
    for name in panel() + ["mouse"]:
        w = (mouse() if name == "mouse" else gtex(name)).subset(g.genes)
        d = np.angle(np.exp(1j * (w.psi - g.psi)))
        d = np.angle(np.exp(1j * (d - np.angle(np.sum(g.amp * np.exp(1j * d))))))
        gain = w.amp * np.linalg.norm(g.amp) / np.linalg.norm(w.amp) / g.amp
        out.append((name, dict(zip(g.genes, d * HOURS)), dict(zip(g.genes, gain))))
    return out


def target_shape(shape: str, rng, genes, shapes) -> tuple[str, dict | None, dict | None]:
    G_ = len(genes)
    if shape == "plausible":
        return shapes[int(rng.integers(len(shapes)))]
    if shape in ("reversed3", "reversed5"):
        idx = rng.choice(G_, 3 if shape == "reversed3" else 5, replace=False)
        return shape, {genes[i]: 12.0 for i in idx}, None
    if shape == "amp5":
        idx = rng.choice(G_, 5, replace=False)
        return shape, None, {genes[i]: 3.0 ** rng.choice([-1.0, 1.0]) for i in idx}
    return shape, None, None


def simulate(comps, n, window, rng, amplitude=1.0, shared_load=None):
    win, jit = WINDOWS[window]
    t, _ = sim.simulate(gtex(), comps, n=n, window_h=win, jitter_h=jit, amplitude=amplitude, depth=DEPTH, tau=TAU,
                        shift_sd=0.2, shared_load=shared_load, seed=int(rng.integers(2 ** 31)))
    return t


# ---- stage 3 simulation ----------------------------------------------------------------------------------------
def s3_one(task) -> dict:
    shape, amp, window, n, rep, seed = task
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([seed, 3, S3_SHAPES.index(shape), int(amp * 10), list(WINDOWS).index(window), n, rep])
    g = gtex()
    label, shift, gain = target_shape(shape, rng, list(g.genes), plausible_shapes() if shape == "plausible" else None)
    comps = {a: sim.Compartment(z=za, psi=PSI) for a, za in zip(ANCHORS, ANCHOR_Z)}
    comps["T"] = sim.Compartment(z=TRUE_GAIN * np.exp(1j * TRUE_OFFSET_H / HOURS), psi=PSI, gene_shift_h=shift,
                                 gene_gain=gain)
    t = simulate(comps, n, window, rng, amplitude=amp)
    ds = Dataset(t.rename(columns={"resection": "donor"}), anchors=list(ANCHORS), waveform=g)
    d = ds.data
    h = A._hosts(d, ds.anchors, ["T"])["T"]
    oh = A.on_host(d, "T", h)
    z = complex(*np.asarray(oh["z"], float)[:2]) if np.ndim(oh["z"]) else complex(oh["z"])
    err = np.angle(np.exp(1j * (np.angle(z) * 1.0 - TRUE_OFFSET_H / HOURS))) * HOURS
    return dict(shape=shape, amp=amp, window=window, n=n, rep=rep, generator=label, offset_err_h=err,
                coupling=float(oh["coupling"]), **wobble_gate(d, "T", ANCHORS, N_BOOT, rng))


# ---- stage 2 simulation ----------------------------------------------------------------------------------------
def stage2(ds: Dataset, anchors, sampling: str, rng_seed: int) -> dict:
    """Anchors-only gate, its shared-state iota verdict and leave-one-donor-out leverage."""
    sub = ds.table[ds.table.compartment.isin(anchors)].rename(columns={"resection": "donor"})
    da = Dataset(sub, anchors=list(anchors), waveform=ds.waveform)
    gt = da.gate(n_perm=GATE_PERM, seed=rng_seed)
    out = dict(p_pairing=gt.p_pairing, p_acrophase=gt.p_acrophase, pairing_z=gt.pairing_z, passes=bool(gt.passes))
    io = G.iota(da.data, list(anchors), sampling, n_boot=IOTA_BOOT, seed=rng_seed)
    out.update(iota=io["iota"], iota_hi=io["iota_hi"], turning=bool(io["iota_hi"] < 1))
    if gt.passes:
        lost, min_z = [], np.inf
        for r in np.unique(sub.donor):
            gl = Dataset(sub[sub.donor != r], anchors=list(anchors), waveform=ds.waveform).gate(n_perm=LOO_PERM,
                                                                                                 seed=rng_seed)
            min_z = min(min_z, gl.pairing_z)
            if not gl.passes:
                lost.append(r)
        out.update(leverage=bool(lost), n_lost=len(lost), loo_min_z=min_z)
    return out


def s2_one(task) -> dict:
    scen, window, n, rep, seed = task
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([seed, 2, S2_SCEN.index(scen), list(WINDOWS).index(window), n, rep])
    g = gtex()
    comps = {a: sim.Compartment(z=1.0, psi=PSI) for a in ANCHORS}
    u = rng.uniform(0.0, 2 * np.pi)
    axis = g.X @ np.array([np.cos(u), np.sin(u)])  # one direction of the clock plane (a fixed phase)
    load = axis + rng.normal(0.0, 0.1, len(g.genes)) if scen == "line" else None
    t = simulate(comps, n, window, rng, amplitude=1.0 if scen == "clock" else 0.0, shared_load=load)
    if scen == "outlier":  # one donor deviates along one random axis in every compartment
        dev = np.exp(3.0 * axis + rng.normal(0.0, 0.1, len(g.genes)))
        r0 = rng.choice(np.unique(t.resection))
        genes = list(g.genes)
        i = t.resection == r0
        t.loc[i, genes] = np.round(t.loc[i, genes].to_numpy(float) * dev)
    ds = Dataset(t.rename(columns={"resection": "donor"}), anchors=list(ANCHORS), waveform=g)
    sampling = "around the clock" if window == "day" else "hospital hours"
    return dict(scenario=scen, window=window, n=n, rep=rep, **stage2(ds, ANCHORS, sampling, int(rng.integers(1e6))))


# ---- runs and summary ------------------------------------------------------------------------------------------
def _run(fn, tasks, jobs, path):
    rows, t0 = [], time.time()
    with Pool(jobs, initializer=limit_threads, initargs=(1,)) as pool:
        for i, row in enumerate(pool.imap_unordered(fn, tasks, chunksize=2)):
            rows.append(row)
            if (i + 1) % 100 == 0 or i + 1 == len(tasks):
                print(f"{path.name}: {i + 1}/{len(tasks)}, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(path, index=False)


def summary(out: Path) -> None:
    s3 = pd.read_csv(out / "s3_replicates.csv")
    g = s3.groupby(["shape", "amp", "window", "n"])
    c3 = pd.DataFrame(dict(reps=g.size(),
                           offset_bias_h=g.offset_err_h.apply(lambda e: np.angle(np.mean(np.exp(1j * e / HOURS))) * HOURS),
                           coupling=g.coupling.mean(), adequate=g.wobble.apply(lambda v: (v == "adequate").mean()),
                           distorted=g.wobble.apply(lambda v: (v == "distorted").mean()),
                           undecided=g.wobble.apply(lambda v: (v == "undecided").mean()),
                           design_limited=g.wobble.apply(lambda v: (v == "design-limited").mean()),
                           median_e=g.e.median(), median_rho=g.rho.median())).reset_index()
    ref = c3[c3["shape"] == "correct"].set_index(["amp", "window", "n"]).coupling
    c3["coupling_ratio"] = [r.coupling / ref[(r.amp, r.window, r.n)] for r in c3.itertuples()]
    c3["biased"] = (c3.offset_bias_h.abs() > B_TOL_H) | (c3.coupling_ratio < CAP_TOL)
    c3.to_csv(out / "s3_cells.csv", index=False)
    unb, bia = c3[~c3.biased], c3[c3.biased]
    good = c3[(c3["shape"] == "correct") & (c3.amp == 1.5) & (c3.window == "day") & (c3.n == 70)]
    tests = pd.DataFrame([
        dict(test="H504b.1", stat="max distorted rate, unbiased cells", value=unb.distorted.max(), cells=len(unb),
             passes=bool(len(unb) and unb.distorted.max() <= 0.05)),
        dict(test="H504b.2", stat="max adequate rate, biased cells", value=bia.adequate.max() if len(bia) else np.nan,
             cells=len(bia), passes=bool(len(bia) == 0 or bia.adequate.max() <= 0.10)),
        dict(test="H504b.3", stat="adequate rate, correct shape, amplitude 1.5, round the clock, n 70",
             value=float(good.adequate.iloc[0]), cells=1, passes=bool(good.adequate.iloc[0] >= 0.5)),
    ])
    tests.to_csv(out / "tests_s3.csv", index=False)
    print(c3.round(3).to_string(index=False))
    print(tests.to_string(index=False))


def summary_s2(out: Path) -> None:
    """A504a: H504a.1-3 from the stage-2 simulation."""
    s2 = pd.read_csv(out / "s2_replicates.csv")
    g2 = s2.groupby(["scenario", "window", "n"])
    c2 = pd.DataFrame(dict(reps=g2.size(), passes=g2.passes.mean(), n_pass=g2.passes.sum(),
                           turning_given_pass=g2.apply(lambda e: e.turning[e.passes].mean()),
                           leverage_given_pass=g2.apply(lambda e: e.leverage[e.passes].astype(float).mean()),
                           turning_all=g2.turning.mean())).reset_index()
    c2.to_csv(out / "s2_cells.csv", index=False)
    ok = c2.n_pass >= 20
    day = c2[ok & (c2.window == "day")]
    line, clock = day[day.scenario == "line"], day[day.scenario == "clock"]
    outl, clk = c2[ok & (c2.scenario == "outlier")], c2[ok & (c2.scenario == "clock")]
    tests = pd.DataFrame([
        dict(test="H504a.1", stat="max turning | pass, shared line, round the clock", value=line.turning_given_pass.max(),
             cells=len(line), passes=bool(len(line) and line.turning_given_pass.max() <= 0.05)),
        dict(test="H504a.2", stat="min turning | pass, shared clock, round the clock",
             value=clock.turning_given_pass.min(), cells=len(clock),
             passes=bool(len(clock) and clock.turning_given_pass.min() >= 0.80)),
        dict(test="H504a.3", stat="min leverage | pass, outlier; max leverage | pass, clock",
             value=f"{outl.leverage_given_pass.min():.3f}; {clk.leverage_given_pass.max():.3f}",
             cells=len(outl) + len(clk), passes=bool(len(outl) and len(clk) and outl.leverage_given_pass.min() >= 0.80
                                                      and clk.leverage_given_pass.max() <= 0.10)),
    ])
    tests.to_csv(out / "tests_s2.csv", index=False)
    print(c2.round(3).to_string(index=False))
    print(tests.to_string(index=False))


def fetal_s2(out: Path) -> None:
    """A504a stage B (descriptive): the stage-2 additions on the A478 four-organ fetal design (free host)."""
    sys.path.insert(0, str(EXP / "A502_fetal_likelihood" / "scripts"))
    import a502
    warnings.filterwarnings("ignore")
    t, wf = a502.capture("e2b_fetal")
    ds = Dataset(t.rename(columns={"resection": "donor"}), anchors=["heart", "kidney", "liver", "lung"], waveform=wf)
    r = stage2(ds, ["heart", "kidney", "liver", "lung"], "around the clock", 0)
    pd.DataFrame([r]).to_csv(out / "fetal_s2.csv", index=False)
    print(r)


def fetal(out: Path) -> None:
    """Descriptive: the wobble gate of the fetal organs that share the host's state (A478 stage 3), host = the other
    three organs (free host, leave-one-out)."""
    sys.path.insert(0, str(EXP / "A502_fetal_likelihood" / "scripts"))
    import a502
    warnings.filterwarnings("ignore")
    t, wf = a502.capture("e2b_fetal")
    organs = ["heart", "kidney", "liver", "lung"]
    ds = Dataset(t.rename(columns={"resection": "donor"}), anchors=organs, waveform=wf)
    d, rows = ds.data, []
    for i, k in enumerate(organs):
        rows.append(dict(compartment=k, **wobble_gate(d, k, organs, 2000, np.random.default_rng([504, i]))))
    pd.DataFrame(rows).to_csv(out / "fetal.csv", index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__ == "__main__":
    ap = parser(__doc__)
    ap.add_argument("stage", choices=["s3", "s2", "summary", "summary_s2", "fetal", "fetal_s2"])
    ap.add_argument("--reps", type=int, default=200)
    a = ap.parse_args()
    out = OUT if a.subsample is None else OUT / "subsample"
    out.mkdir(parents=True, exist_ok=True)
    reps = a.subsample if a.subsample is not None else a.reps
    seed = 5041 + a.seed  # A504a registered run: fresh draws (the pilot used 504)
    if a.stage == "s3":
        seed = 5042 + a.seed  # A504b registered run (the pilots used 504 and 777)
        _run(s3_one, [(s, am, w, n, r, seed) for s in S3_SHAPES for am in AMPS for w in WINDOWS for n in NS
                       for r in range(reps)],
             a.jobs, out / "s3_replicates.csv")
    elif a.stage == "s2":
        _run(s2_one, [(s, w, n, r, seed) for s in S2_SCEN for w in WINDOWS for n in NS for r in range(reps)],
             a.jobs, out / "s2_replicates.csv")
    elif a.stage == "summary":
        summary(out)
    elif a.stage == "summary_s2":
        summary_s2(out)
    elif a.stage == "fetal_s2":
        fetal_s2(out)
    else:
        fetal(out)
