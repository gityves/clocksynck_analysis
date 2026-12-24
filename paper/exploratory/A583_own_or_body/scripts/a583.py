"""A583 (registered in paper/docs/registered_experiments.md): when an organ's clock and the body's time part, which one do its outputs
follow? GTEx, several organs per donor, hours of death not used.

    python a583.py check                       # simulated persons with a known answer (real donor-by-tissue table)
    python a583.py score --group sudden|icu|slow
    python a583.py compare                     # groups side by side, tests
Outputs (`../output/`): check.csv, tissues_<group>.csv, pooled_<group>.csv, boot_<group>.npz (pooled values only), tests.csv.
Aggregates per tissue only.
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER), str(PAPER / "exploratory/A582_disease_outputs/scripts")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_BOOT, MIN_DONORS = 583, 200, 1000, 60
GROUPS = dict(sudden=(1, 2), icu=(0,), slow=(3, 4))
SKIP = ("Brain", "Whole Blood", "Testis", "Cells", "Spleen", "Pituitary", "Ovary", "Uterus", "Vagina", "Prostate", "Breast")
ORGAN = {"Adipose - Subcutaneous": "fat", "Adipose - Visceral (Omentum)": "fat", "Artery - Aorta": "artery", "Artery - Coronary": "artery",
         "Artery - Tibial": "artery", "Colon - Sigmoid": "gut wall", "Colon - Transverse": "colon", "Esophagus - Gastroesophageal Junction": "gut wall",
         "Esophagus - Muscularis": "gut wall", "Esophagus - Mucosa": "gullet mucosa", "Heart - Atrial Appendage": "heart", "Heart - Left Ventricle": "heart",
         "Skin - Not Sun Exposed (Suprapubic)": "skin", "Skin - Sun Exposed (Lower leg)": "skin",
         **{f"Brain - {t}": "brain" for t in ("Cerebellum", "Cerebellar Hemisphere", "Cortex", "Frontal Cortex (BA9)")}}      # brain: post hoc only
SISTERS = [("Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)"), ("Heart - Atrial Appendage", "Heart - Left Ventricle"),
           ("Esophagus - Gastroesophageal Junction", "Esophagus - Muscularis"), ("Adipose - Subcutaneous", "Adipose - Visceral (Omentum)"),
           ("Artery - Aorta", "Artery - Tibial")]


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


class States:
    """donors x tissues arrays: clock state x, its shared-variance term q, output states y (programme first, then companions)."""

    def __init__(self, donors, tissues, n_prog):
        self.donors, self.tissues = list(donors), list(tissues)
        n, t = len(self.donors), len(self.tissues)
        self.x, self.q = np.full((n, t), np.nan, complex), np.full((n, t), np.nan)
        self.y = np.full((n, t, n_prog), np.nan, np.complex64)

    def put(self, tissue, donors, S_x, S_q, Y):
        i, j = [self.donors.index(d) for d in donors], self.tissues.index(tissue)
        self.x[i, j], self.q[i, j], self.y[i, j] = S_x, S_q, Y


def organ(t):
    return ORGAN.get(t, t)


def moments(s: States, w=None):
    """Weighted cross-moments over donors, re-centred per tissue: M = E[x_T x_S*], n, Q = shared variance of x_T, N = E[y_T x_S*] per
    programme (T x S x P)."""
    w = np.ones(len(s.donors)) if w is None else np.asarray(w, float)
    have = np.isfinite(s.q)
    W = w[:, None] * have
    x, y = np.where(have, s.x, 0), np.where(have[:, :, None], s.y, 0)
    mean = (W * x).sum(0) / np.maximum(W.sum(0), 1e-9)
    x = np.where(have, x - mean, 0)
    y = np.where(have[:, :, None], y - (W[:, :, None] * y).sum(0) / np.maximum(W.sum(0), 1e-9)[None, :, None], 0)
    n = have.T.astype(float) @ (w[:, None] * have)
    M = x.T @ (w[:, None] * np.conj(x)) / np.maximum(n, 1)
    N = np.einsum("itp,is->tsp", y, w[:, None] * np.conj(x), optimize=True) / np.maximum(n, 1)[:, :, None]
    q = np.where(have, s.q, 0)
    Q = (W * q).sum(0) / np.maximum(W.sum(0), 1e-9) - np.abs(mean) ** 2      # centred like M and N
    return M, N, Q, n


def rank_one(M, n, use, iters=200):
    """c with M_TS ~ c_T c_S* over the pairs in `use` (weights n)."""
    w = np.where(use, n, 0.0)
    k = int(np.argmax((w * np.abs(M)).sum(1)))
    c = np.where(np.arange(len(M)) == k, 1.0, 0.0).astype(complex)
    c = np.where(use[:, k], M[:, k], 1e-3)
    c[k] = 1.0
    c = c * np.sqrt(np.nanmedian(np.abs(M[use])) / max(np.median(np.abs(c)) ** 2, 1e-12))
    for _ in range(iters):
        new = (w * M) @ c / np.maximum(w @ (np.abs(c) ** 2), 1e-12)   # least squares of row T on c_S*; its scale is the inverse of c's,
        c = (c + new) / 2                                             # so the mean of the two converges
    return c


def shares(s: States, w=None):
    """kappa (T), R (T x P), g (T x P), and the slope on the clock's own departure o (T x P)."""
    M, N, Q, n = moments(s, w)
    org = np.array([organ(t) for t in s.tissues])
    use = (org[:, None] != org[None]) & (n >= 20)
    c = rank_one(M, n, use)
    kappa = np.abs(c) ** 2 / Q
    b = np.where(use, n, 0.0)
    fit = c[:, None] * np.conj(c)[None]                               # model moments: free of the sampling noise of single pairs
    den = (b * np.abs(fit) ** 2).sum(1)
    R = np.einsum("ts,tsp->tp", b * np.conj(fit), N) / den[:, None]
    g = np.einsum("ttp->tp", N) / Q[:, None]
    o = (g - kappa[:, None] * R) / (1 - kappa)[:, None]
    return kappa, R, g, o, (M, N, Q, n, c)


def split(s: States, w=None, sisters=True):
    """Pairs (u, v) with u = L v for the true local share L, polynomials in the moments (no division by a noisy loading). With c, r the
    loadings of a tissue's clock and outputs on the body's time: u = c (E[y x*] - r c*), v = (S_x - |c|^2) r; per sister pair the same
    with the outputs of one tissue against the clock of the other."""
    kappa, R, _, _, (M, N, Q, n, c) = shares(s, w)
    r = c[:, None] * R
    u = c[:, None] * (np.einsum("ttp->tp", N) - np.conj(c)[:, None] * r)
    v = (Q - np.abs(c) ** 2) * r[:, 0]
    us, vs, ks = [], [], []
    for a, b in SISTERS if sisters else ():
        if a in s.tissues and b in s.tissues:
            for t, o in ((a, b), (b, a)):
                i, j = s.tissues.index(t), s.tissues.index(o)
                body = c[i] * np.conj(c[j])
                us.append(c[i] * (N[i, j] - np.conj(c[j]) * r[i]))
                vs.append((M[i, j] - body) * r[i, 0])
                ks.append(float((body / M[i, j]).real))                # share of what the sisters share that is the body's
    return kappa, R, u, v, np.array(us), np.array(vs), np.array(ks)


def pooled_share(u, v, U, V, use):
    """L from u = L v over tissues (weights 1 / variance of u), the sampling covariance of u and v taken off with the bootstrap; replicates
    carry that noise twice. u: tissues x programmes; v: tissues (programme); U, V: replicates."""
    dU, dV = U - U.mean(0), V - V.mean(0)
    cov = np.einsum("btp,bt->tp", dU, np.conj(dV)).real / len(V)
    var, vu = np.mean(np.abs(dV) ** 2, 0), np.mean(np.abs(dU[:, :, 0]) ** 2, 0)
    w = np.where(use, 1 / vu, 0.0)
    den = (w * (np.abs(v) ** 2 - var)).sum()
    L = (w[:, None] * ((u * np.conj(v)[:, None]).real - cov)).sum(0) / den
    boot = (w * ((U[:, :, 0] * np.conj(V)).real - 2 * cov[:, 0])).sum(1) / (w * (np.abs(V) ** 2 - 2 * var)).sum(1)
    return L, boot, ((u[:, 0] * np.conj(v)).real - cov[:, 0]) / (np.abs(v) ** 2 - var), w / w.sum()


def read(s: States, rng, n_boot=N_BOOT, sisters=True):
    kappa, R, u, v, us, vs, ks = split(s, None, sisters)
    nd, base = len(s.donors), np.abs(R)
    p_R = (1 + (base[:, 1:] >= base[:, :1]).sum(1)) / base.shape[1] if R.shape[1] > 1 else np.zeros(len(R))
    ok = (p_R <= 0.05) & (kappa >= 0.1) & (kappa <= 0.9)
    reps = [split(s, rng.multinomial(nd, np.ones(nd) / nd).astype(float), sisters) for _ in range(n_boot)]
    U, V = np.array([r[2] for r in reps]), np.array([r[3] for r in reps])
    q = lambda x: np.nanquantile(x, [.025, .975])   # noqa: E731
    out, boot = dict(tissues=int(ok.sum())), np.full(n_boot, np.nan)
    each, weight = np.full(len(v), np.nan), np.zeros(len(v))
    if ok.sum() >= 3:
        L, boot, each, weight = pooled_share(u, v, U, V, ok)
        lo, hi = q(boot)
        out.update(L=float(L[0]), L_lo=float(lo), L_hi=float(hi), kappa=float(kappa @ weight))
        if len(L) > 1:
            out.update(companion_median=float(np.median(L[1:])), companion_q95=float(np.quantile(L[1:], .95)), p_companion=float((1 + (L[1:] >= L[0]).sum()) / len(L)))
    if sisters and us is not None and len(us):
        use = (ks <= 0.8) & (ks >= 0)
        if use.sum() >= 2:
            L, bs, _, _ = pooled_share(us, vs, np.array([r[4] for r in reps]), np.array([r[5] for r in reps]), use)
            lo, hi = q(bs)
            out.update(sister_pairs=int(use.sum()), sister_L=float(L[0]), sister_lo=float(lo), sister_hi=float(hi), sister_body_share=float(np.median(ks[use])),
                       sister_companion_q95=float(np.quantile(L[1:], .95)) if len(L) > 1 else np.nan)
    T = pd.DataFrame(dict(tissue=s.tissues, organ=[organ(t) for t in s.tissues], donors=np.isfinite(s.q).sum(0), kappa=kappa, R=np.abs(R[:, 0]),
                          R_h=np.angle(R[:, 0]) * 12 / np.pi, p_R=p_R, L=each, weight=weight, read=ok))
    return T, out, boot


def load_group(group, programmes):
    """States of every tissue; programmes: dict tissue -> Waveform (or one Waveform for all)."""
    from common import gtex
    pb, don = gtex.load(hardy=GROUPS[group], genes="all", require_tod=False, min_donors=MIN_DONORS)
    pb = pb[~pb.compartment.str.startswith(SKIP)]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    tissues = sorted(t for t in pb.compartment.unique() if not isinstance(programmes, dict) or t in programmes)
    s = States(sorted(pb.donor.unique()), tissues, N_SETS + 1)
    for j, t in enumerate(tissues):
        r = pb[pb.compartment == t].set_index("donor")
        X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.index, ["age", "male", "ischaemic_h"]])
        w = C.restrict(programmes[t] if isinstance(programmes, dict) else programmes, X.level.index)
        z = np.zeros(len(r))
        x, q = C._set_terms(X, C.CLOCK, z)
        Y = np.array([C._set_terms(X, v, z)[0] for v in (w, *C.matched_programmes(X, w, N_SETS, [SEED, j]))]).T
        s.put(t, list(X.y.index), x, q, Y)
    return s


def simulate(s: States, L_true, rng):
    """Persons with the real donor-by-tissue table: body time z ~ N(0, 1), clocks c_T z + own departure, outputs with local share L."""
    kappa, R, g, o, (M, N, Q, n, c) = shares(s)
    nd, nt = s.x.shape
    z = (rng.normal(size=nd) + 1j * rng.normal(size=nd)) / np.sqrt(2)
    kap = np.clip(kappa, .15, .85)
    amp = np.abs(c)
    out = States(s.donors, s.tissues, 1)
    noise_x = np.nanmean(np.abs(s.x) ** 2, 0) - Q                      # measurement noise of the clock reading
    vy = np.nanvar(s.y[:, :, 0], 0)
    org = pd.factorize(np.array([organ(t) for t in s.tissues]))[0]
    own, shared = ((rng.normal(size=(nd, k)) + 1j * rng.normal(size=(nd, k))) / np.sqrt(2) for k in (nt, org.max() + 1))
    phase = c / amp
    d = (own + shared[:, org] * phase) / np.sqrt(2) * amp * np.sqrt((1 - kap) / kap)
    body = c[None] * z[:, None]
    ex = (rng.normal(size=(nd, nt)) + 1j * rng.normal(size=(nd, nt))) / np.sqrt(2) * np.sqrt(np.maximum(noise_x, 1e-3))
    x = body + d + ex
    y = R[:, 0] * (body + L_true * d)
    ey = np.sqrt(np.maximum(vy - np.var(y, 0), 0.2 * vy))
    y = y + (rng.normal(size=(nd, nt)) + 1j * rng.normal(size=(nd, nt))) / np.sqrt(2) * ey
    have = np.isfinite(s.q)
    out.x, out.q = np.where(have, x, np.nan), np.where(have, np.abs(x) ** 2 - np.maximum(noise_x, 1e-3), np.nan)
    out.y = np.where(have, y, np.nan)[:, :, None].astype(np.complex64)
    return out


def stage_check(args):
    s = load_group("sudden", C.shared_programme())
    lite = States(s.donors, s.tissues, 1)
    lite.x, lite.q, lite.y = s.x, s.q, s.y[:, :, :1]
    rows = []
    for L in (0.0, 0.5, 1.0):
        for r in range(100):
            rng = np.random.default_rng([SEED, int(10 * L), r])
            T, o, _ = read(simulate(lite, L, rng), rng, n_boot=200)
            rows.append(dict(true=L, L=o["L"], covered=o["L_lo"] <= L <= o["L_hi"], tissues=o["tissues"], width=o["L_hi"] - o["L_lo"],
                             sister=o.get("sister_L", np.nan), sister_covered=o.get("sister_lo", np.nan) <= L <= o.get("sister_hi", np.nan),
                             sister_width=o.get("sister_hi", np.nan) - o.get("sister_lo", np.nan)))
        log("true", L, "done")
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "check.csv", index=False)
    print(d.groupby("true").agg(mean=("L", "mean"), sd=("L", "std"), covered=("covered", "mean"), width=("width", "mean"), tissues=("tissues", "mean"),
                                 sister=("sister", "mean"), sister_sd=("sister", "std"), sister_covered=("sister_covered", "mean"), sister_width=("sister_width", "mean")).round(3).to_string())


def stage_score(args):
    if args.programme == "shared":
        P = C.shared_programme()
    else:
        t = pd.read_csv(PAPER / "exploratory/A582_disease_outputs/output/tissue_programmes.csv")
        P = {k: Waveform(tuple(g.gene), g.amp.to_numpy(float), g.hour.to_numpy(float) * C.W24, name=k) for k, g in t.groupby("tissue") if len(g) >= 50}
    s = load_group(args.group, P)
    log(args.group, len(s.donors), "donors", len(s.tissues), "tissues")
    T, o, pb = read(s, np.random.default_rng([SEED, list(GROUPS).index(args.group)]))
    tag = f"{args.group}_{args.programme}"
    T.to_csv(OUT / f"tissues_{tag}.csv", index=False)
    pd.DataFrame([dict(group=args.group, programme=args.programme, donors=len(s.donors), **o)]).to_csv(OUT / f"pooled_{tag}.csv", index=False)
    np.savez_compressed(OUT / f"boot_{tag}.npz", L=pb)
    pd.set_option("display.width", 220, "display.max_columns", 40)
    print(T.round(2).to_string(index=False))
    print(pd.Series(o).round(3).to_string())


def stage_compare(_):
    P = pd.concat([pd.read_csv(f) for f in sorted(OUT.glob("pooled_*.csv"))], ignore_index=True)
    rows = []
    for prog, g in P.groupby("programme"):
        L = {r.group: r for r in g.itertuples()}
        for k, r in L.items():
            rows.append(dict(programme=prog, test="H583.1" if k == "sudden" else "H583.3", group=k, value=r.L, lo=r.L_lo, hi=r.L_hi, detail=f"{r.tissues} tissues; companions q95 {r.companion_q95:.2f}",
                             passed=bool(r.L_lo > 0 and r.L > r.companion_q95)))
            rows.append(dict(programme=prog, test="H583.2" if k == "sudden" else "H583.3", group=k, value=r.L, lo=r.L_lo, hi=r.L_hi, detail="below 1", passed=bool(r.L_hi < 1)))
            if hasattr(r, "sister_L"):
                rows.append(dict(programme=prog, test="H583.4", group=k, value=r.sister_L, lo=r.sister_lo, hi=r.sister_hi, detail=f"{r.sister_pairs:.0f} readings; companions q95 {r.sister_companion_q95:.2f}",
                                 passed=bool(r.sister_lo > 0)))
        for k in ("icu", "slow"):
            if k in L and "sudden" in L:
                a, b = (np.load(OUT / f"boot_{v}_{prog}.npz")["L"] for v in (k, "sudden"))
                d = a - b
                rows.append(dict(programme=prog, test="H583.3", group=f"{k} - sudden", value=L[k].L - L["sudden"].L, lo=np.quantile(d, .025), hi=np.quantile(d, .975), detail="difference of local shares"))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 200)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("check", "score", "compare"))
    ap.add_argument("--group", default="sudden", choices=tuple(GROUPS))
    ap.add_argument("--programme", default="shared", choices=("shared", "tissue"))
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(4)
    warnings.filterwarnings("ignore")
    {"check": stage_check, "score": stage_score, "compare": stage_compare}[a.stage](a)
