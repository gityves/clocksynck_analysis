"""A570: is the psoriatic delay one late clock, or a change of shape or of a few genes? (registered_experiments.md)

    python a570.py sim [--n 200 --jobs 4]    gate V570 (no real delay is computed)
    python a570.py real [--jobs 4]           real data, after the gate
Sign here: positive = lesion later (clocksync's offset negated).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import least_squares
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path[:0] = [str(EXP / d / "scripts") for d in ("A347_inflamed_skin", "A336_two_readouts", "A460_shape_robustness",
                                                   "A521_lesion_profile")]
import a347 as A  # noqa: E402
import a451 as H  # noqa: E402
import a460 as E  # noqa: E402
import a521 as L  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync import stats as ST  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parent / "output"
WF = A.WF14
GENES = list(WF.genes)
PSI = np.asarray(WF.psi, float)
HRS = 12 / np.pi


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


# ---- free-amplitude model ----------------------------------------------------------------------------------------
def crosscorr(y):
    """Patient-weighted pooled cross-correlation (lesion genes x uninvolved genes); y = [(lesion, uninvolved), ...]."""
    tot, n = 0, 0
    for a, b in y:
        a, b = a - a.mean(0), b - b.mean(0)
        c = (a.T @ b) / np.sqrt(np.outer((a ** 2).sum(0), (b ** 2).sum(0)))
        tot, n = tot + len(a) * c, n + len(a)
    return tot / n


def centred(y):
    """The same after centring the genes within each sample."""
    return crosscorr([(a - a.mean(1, keepdims=True), b - b.mean(1, keepdims=True)) for a, b in y])


def unit(p):
    return np.column_stack([np.cos(p), np.sin(p)])


def model(x, psi, own, centre):
    G = len(psi)
    a, b = x[:G] ** 2, x[G:2 * G] ** 2
    d = np.full(G, x[2 * G])
    if own is not None:
        d[own] = x[2 * G + 3]
    l1, l2 = x[2 * G + 1:2 * G + 3]
    m = np.hypot(l1, l2)
    r = np.tanh(m) / max(m, 1e-9)  # state covariance: trace 1, anisotropy below 1
    S = 0.5 * np.array([[1 + r * l1, r * l2], [r * l2, 1 - r * l1]])
    M = (a[:, None] * unit(psi + d)) @ S @ (b[:, None] * unit(psi)).T
    return M - M.mean(0) - M.mean(1)[:, None] + M.mean() if centre else M


def fit(C, psi, own=None, centre=False, x0=None):
    """(delay [h], own delay of gene `own` [h], parameters); several starts for the state covariance unless x0."""
    G = len(psi)
    starts = [x0] if x0 is not None else [np.r_[np.full(2 * G, .75), 0., l1, l2]
                                          for l1, l2 in ((0, 0), (.8, 0), (-.8, 0), (0, .8), (0, -.8))]
    best = None
    for s in starts:
        if own is not None and len(s) == 2 * G + 3:
            s = np.r_[s, s[2 * G]]

        def resid(x):  # last term: equal size of the two amplitude vectors (their ratio is not identified)
            return np.r_[(model(x, psi, own, centre) - C).ravel(), 1e-2 * ((x[:G] ** 4).sum() - (x[G:2 * G] ** 4).sum())]
        f = least_squares(resid, s, max_nfev=300)
        if best is None or f.cost < best.cost:
            best = f
    return wrap(best.x[2 * G] * HRS), (wrap(best.x[2 * G + 3] * HRS) if own is not None else np.nan), best.x


# ---- data --------------------------------------------------------------------------------------------------------
def logs(data):
    return {k: (L.log_expr(c, GENES, n), L.log_expr(r, GENES, n)) for k, (c, r, n) in data.items()}


def load(which):
    return H.pairs_all(H.builder()) if which == "heldout" else A.pairs_all(which, A.builder())


def resample(y, rng):
    out = []
    for a, b in y:
        i = rng.integers(0, len(a), len(a))
        out.append((a[i], b[i]))
    return out


# ---- simulation --------------------------------------------------------------------------------------------------
def sim_setup():
    y = logs(load("psoriasis"))
    p = pd.read_csv(EXP / "A521_lesion_profile/output/score/profiles.csv")
    p = p[(p.disease == "psoriasis") & (p.readout.astype(str) == "14")].set_index("gene").loc[GENES]
    n = sum(len(v[0]) for v in y.values())
    cov = [sum(len(v[j]) * np.cov(v[j].T) for v in y.values()) / n for j in (0, 1)]
    return dict(n=[len(v[0]) for v in y.values()], cov=cov, amp=[p.lesion_rel_amp.to_numpy(), p.reverse_rel_amp.to_numpy()])


def simulate(st, share, delay, nr1d1, rng):
    """Series of (lesion, uninvolved) log expression. `share`: clock part of the clock genes' total variance."""
    psi_l = PSI.copy()
    psi_l[GENES.index("NR1D1")] += nr1d1 / HRS
    th = np.linspace(8, 18, 200) / HRS
    lam, noise = [], []
    for c, a, psi in zip(st["cov"], st["amp"], (psi_l, PSI)):
        w = np.cov((a * np.cos(th[:, None] - psi)).T)
        lam.append(np.sqrt(share * np.trace(c) / np.trace(w)))
        e, v = np.linalg.eigh(c - lam[-1] ** 2 * w)
        noise.append(v * np.sqrt(np.clip(e, 1e-4, None)))
    out = []
    for n in st["n"]:
        t, r = rng.uniform(8, 18, n) / HRS, np.exp(rng.normal(0, .15, n))
        a = lam[0] * r[:, None] * st["amp"][0] * np.cos(t[:, None] - delay / HRS - psi_l)
        b = lam[1] * r[:, None] * st["amp"][1] * np.cos(t[:, None] - PSI)
        out.append((a + rng.normal(size=(n, 14)) @ noise[0].T, b + rng.normal(size=(n, 14)) @ noise[1].T))
    return out


def as_frames(y):
    def f(v):
        return pd.DataFrame(v / np.log(2), columns=GENES)
    return {str(i): (f(a), f(b), False) for i, (a, b) in enumerate(y)}


def standard(data, wc, wr):
    """A347 estimator with patient weights: (delay [h], |link|)."""
    n = sum(len(v[0]) for v in data.values())
    z = sum(len(v[0]) * A.ccorr_one(E.diff_pairs(*v, wc, wr)) for v in data.values()) / n
    return -np.angle(z) * HRS, abs(z)


def one_sim(st, share, delay, nr, seed, n_boot=100):
    rng = np.random.default_rng(seed)
    y = simulate(st, share, delay, nr, rng)
    d, C = as_frames(y), crosscorr(y)
    core = L.READOUTS["core"]
    row = dict(delay=delay, nr1d1=nr)
    row["std14"], row["link"] = standard(d, WF, WF)
    row["stdcore"] = standard(d, core, core)[0]
    les, non = (L.measured_waveforms(WF, L.profile(d, WF, reverse=r))[0] for r in (False, True))
    row["own14"] = standard(d, les, non)[0]
    row["free14"], _, x = fit(C, PSI)
    b = np.array([fit(crosscorr(resample(y, rng)), PSI, x0=x)[0] for _ in range(n_boot)])
    row["free14_lo"] = row["free14"] + np.quantile(wrap(b - row["free14"]), .05)
    k = np.array([g != "NR1D1" for g in GENES])
    row["free13"] = fit(C[np.ix_(k, k)], PSI[k])[0]
    dd, dg, _ = fit(C, PSI, own=GENES.index("NR1D1"), x0=x)
    row["D_NR1D1"] = wrap(dg - dd)
    return row


def sim(n, jobs, out):
    st = sim_setup()
    links = {}
    for s in (.1, .2, .3, .4, .5, .6, .7):  # clock share that gives the real paired link
        links[s] = np.mean([standard(as_frames(simulate(st, s, 1.5, 0, np.random.default_rng([570, 0, i]))), WF, WF)[1]
                            for i in range(20)])
    share = min(links, key=lambda s: abs(links[s] - .65))
    print("link per clock share", {k: round(float(v), 2) for k, v in links.items()}, "used", share, flush=True)
    R = []
    for j, (d, nr) in enumerate(((0., 0.), (1.5, 0.), (0., 4.))):
        R += Parallel(jobs)(delayed(one_sim)(st, share, d, nr, [570, 1, j, i]) for i in range(n))
        print("scenario", d, nr, "done", flush=True)
    R = pd.DataFrame(R)
    out.mkdir(parents=True, exist_ok=True)
    R.to_csv(out / "sim.csv", index=False)
    S = []
    for (d, nr), x in R.groupby(["delay", "nr1d1"]):
        for m in ("std14", "stdcore", "own14", "free14", "free13", "D_NR1D1"):
            S.append(dict(delay=d, nr1d1=nr, read=m, median=x[m].median(), q05=x[m].quantile(.05), q95=x[m].quantile(.95),
                          claimed=(x.free14_lo > 0).mean() if m == "free14" else np.nan))
    S = pd.DataFrame(S)
    S.to_csv(out / "sim_summary.csv", index=False)
    f = S[(S["read"] == "free14") & (S.nr1d1 == 0)].set_index("delay")
    ok = (abs(f.loc[0, "median"]) <= .25 and f.loc[0, "claimed"] <= .08 and 1.2 <= f.loc[1.5, "median"] <= 1.8
          and f.loc[1.5, "claimed"] >= .8)
    print(S.round(2).to_string(index=False), "\nmean link", round(R.link.mean(), 2), "\nV570", "PASS" if ok else "FAIL")
    (out / "V570.txt").write_text("PASS" if ok else "FAIL")


# ---- real data ---------------------------------------------------------------------------------------------------
def keep(*drop):
    return np.array([g not in drop for g in GENES])


def variants():
    skin = cs.gtex("Skin - Not Sun Exposed (Suprapubic)").table()
    return {"14": (keep(), PSI, False), "without NR1D1": (keep("NR1D1"), PSI, False),
            "core": (keep("PER1", "PER2", "NR1D1"), PSI, False), "without CRY2, RORA": (keep("CRY2", "RORA"), PSI, False),
            "genes centred": (keep(), PSI, True), "GTEx skin peaks": (keep(), skin.loc[GENES, "psi_h"].to_numpy() / HRS, False)}


def estimates(y, V, x0=None, xg=None):
    """All delays of one data set; returns (estimates, starting points)."""
    C, est, s0, sg = crosscorr(y), {}, {}, {}
    for n, (m, p, c) in V.items():
        est[n], _, s0[n] = fit((centred(y) if c else C)[np.ix_(m, m)], p[m], centre=c, x0=x0[n] if x0 else None)
    for i, g in enumerate(GENES):
        d, dg, sg[g] = fit(C, PSI, own=i, x0=xg[g] if xg else s0["14"])
        est[f"own {g}"], est[f"D {g}"] = dg, wrap(dg - d)
    return pd.Series(est, dtype=float), s0, sg


def boot_one(y, V, x0, xg, seed):
    return estimates(resample(y, np.random.default_rng(seed)), V, x0, xg)[0]


def own_profiles():
    """H570.4: each tissue on its own measured profile; A347 weights and label swaps."""
    rows = []
    for d, name in enumerate(A.DISEASES):
        data = load(name)
        size = {k: len(v[0]) for k, v in data.items()}
        rng = np.random.default_rng([570, 3, d])
        F = {k: rng.random((2000, m)) < .5 for k, m in size.items()}
        F0 = {k: np.zeros((1, m), bool) for k, m in size.items()}
        for lab, base in (("14", WF), ("without NR1D1", WF.drop(["NR1D1"]))):
            w = A.weights_of(data, base, d, "14", 1000)
            les, non = (L.measured_waveforms(base, L.profile(data, base, reverse=r)) for r in (False, True))
            for j, kind in enumerate(("S_amp", "S_full")):
                pr = {k: E.diff_pairs(*data[k], les[j], non[j]) for k in data}
                o = A.offsets(pr, w, F0)[0]
                rows.append(dict(disease=name, genes=lab, profile=kind, delay_h=-o,
                                 p=ST.perm_p(A.offsets(pr, w, F), o, "less", tie=0.0)))
    return pd.DataFrame(rows)


def real(jobs, n_boot=500):
    if not (OUT / "V570.txt").exists():
        sys.exit("simulation first")
    V, rows, B = variants(), [], {}
    for s, name in enumerate(("psoriasis", "heldout", "atopic_dermatitis")):
        y = list(logs(load(name)).values())
        e, x0, xg = estimates(y, V)
        b = pd.DataFrame(Parallel(jobs)(delayed(boot_one)(y, V, x0, xg, [570, 2, s, r]) for r in range(n_boot)))
        b = pd.DataFrame(wrap(b[e.index] - e), columns=e.index) + e
        e["14 minus without NR1D1"] = e["14"] - e["without NR1D1"]
        b["14 minus without NR1D1"] = b["14"] - b["without NR1D1"]
        B[name] = (e, b)
        for q in e.index:
            sd = b[q].std()
            rows.append(dict(set=name, quantity=q, delay_h=e[q], lo90=b[q].quantile(.05), hi90=b[q].quantile(.95), sd=sd,
                             p=2 * norm.sf(abs(e[q]) / sd)))
        C, x = crosscorr(y), x0["14"]
        r = np.corrcoef(model(x, PSI, None, False).ravel(), C.ravel())[0, 1]
        pd.DataFrame(dict(gene=GENES, lesion=x[:14] ** 2, uninvolved=x[14:28] ** 2, fit_r=r)).to_csv(OUT / f"amplitudes_{name}.csv", index=False)
        print(name, "done; correlation of model and data", round(r, 2), flush=True)
    for q in ("14", "without NR1D1", "core"):
        d = B["psoriasis"][1][q] - B["atopic_dermatitis"][1][q]
        rows.append(dict(set="psoriasis minus atopic", quantity=q, delay_h=B["psoriasis"][0][q] - B["atopic_dermatitis"][0][q],
                         lo90=d.quantile(.05), hi90=d.quantile(.95), sd=d.std()))
    R = pd.DataFrame(rows)
    for name in B:  # Holm over the 14 genes
        o = R.loc[(R.set == name) & R.quantity.str.startswith("D "), "p"].sort_values()
        R.loc[o.index, "p_holm"] = np.minimum(1, np.maximum.accumulate(o.to_numpy() * np.arange(14, 0, -1)))
    R.to_csv(OUT / "real.csv", index=False)
    own = own_profiles()
    own.to_csv(OUT / "own_profile.csv", index=False)
    print(R.round(3).to_string(index=False), "\n", own.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["sim", "real"])
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true", help="write the simulation to output/smoke")
    a = ap.parse_args()
    limit_threads(1)
    sim(a.n, a.jobs, OUT / "smoke" if a.smoke else OUT) if a.stage == "sim" else real(a.jobs)
