"""A537 power note (simulation only): can the share of the cancer cells' (and fibroblasts') cross-half clock state explained by
the measured blocks B1-B4 / B* be recovered, and does a state independent of every block stay clock-shaped after the blocks are
removed?  Registered in paper/docs/registered_experiments.md ("A537", Power note).

BLIND: no statistic is computed on the real clock-gene structure of any unit. In every replicate the 14 clock genes' (A, B)
log-fraction pairs are permuted across patients within stratum (a486.background: the same permutation for both halves of a
patient) BEFORE a shared state is planted by binomial thinning. The estimators (`analyse`, `calibrate`) accept only `Sim` objects,
which only `simulate` can build. The real blocks and random blocks are non-clock covariates; the companions are real non-clock genes.

Statistic. T = template-signed cross-half covariance: for each clock gene g, the other half's leave-g-out state (a486._phases
fit: offset + 2 plane coordinates z) and the gene's residual u = y_g - offset in this half; c_g = mean(u * (z1 + i z2));
T = 1/2 sum over both directions of sum_g w_g Re(exp(-i psi_g) c_g), w_g = amp_g / sum amp (units: log-fraction variance; a state
removed from both halves by the block takes T to 0). C_x is a486.c_cross (re-implemented in batch; checked equal).
Share of a block = 1 - (T_resid - T0) / (T_raw - T0), cross-fitted, with T0 the mean of T over 500 within-stratum gene-wise
permutations of the replicate's raw halves (T0 ~ -0.05: the leave-one-out state estimator is negative-biased under the null and
the bias is unchanged by residualisation, so the registered 1 - T_resid / T_raw overshoots 1; it is also reported, `share_unc`): half A is residualised on the block of half B and vice versa (within
strata, global OLS on all patients of the unit, strata-centred), then each cancer is re-centred within its own strata and the
per-cancer statistics are pooled with patient weights (A486).

Scenarios (per unit, 100 replicates): a_B2 / a_B3 the planted state (2 plane coordinates) is a random linear combination of the
real block (columns standardised, patient mean of the two halves), scaled to mean |state|^2 = r^2; b: unit-modulus state with
uniform random phase independent of every block. r is calibrated per unit and scenario so that the pooled raw C_x of the
simulation equals the observed A486 value (cancer 0.434, fibroblast 0.820).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A537_shared_state/scripts/a537_power.py --jobs 4
    python a537_power.py --check          (tiny sizes)
"""
from __future__ import annotations

import argparse
import os
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import blocks as BL  # noqa: E402
import a486 as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402

OUT = Path(os.environ["A537_OUT"]) if "A537_OUT" in os.environ else HERE.parents[1] / "output" / "power"
BASE = S.BASE
G = len(BASE.genes)
SEED = 537
TARGET = {"cancer": 0.4336347387289681, "fibroblast": 0.8194767671183694}  # A486 tests.csv, pooled C_x (14 genes)
VARIANTS = ["B1", "B2", "B3", "B4", "comb", "Bstar"]
SCEN = ["a_B2", "a_B3", "b"]
N_SET = 200
log = BL.log


# ---- blindness guard -----------------------------------------------------------------------------------------------------
_TOKEN = object()


class Sim:
    """Strata-centring-free log fractions (patients x 14) of the two halves, built by `simulate` only."""
    def __init__(self, yA, yB, token):
        if token is not _TOKEN:
            raise RuntimeError("Sim objects come from simulate() only: no statistic on real clock-gene counts (A537 blindness)")
        self.yA, self.yB = yA, yB


def _need(sim):
    if not isinstance(sim, Sim):
        raise RuntimeError("blindness guard: estimators take simulated clock genes only")


# ---- batched statistic ---------------------------------------------------------------------------------------------------
class Est:
    """Batched C_x and T for (B, n, 14) halves of one cancer."""
    def __init__(self, wf=BASE):
        self.w = wf.amp / wf.amp.sum()
        self.psi = wf.psi
        M = np.column_stack([np.ones(G), wf.X])
        self.P = np.zeros((G, G, 3))
        for g in range(G):
            keep = np.arange(G) != g
            Mk = M[keep]
            self.P[g][keep] = Mk @ np.linalg.inv(Mk.T @ Mk)

    def direction(self, yS, yT):
        coef = np.einsum("bni,gik->bngk", yS, self.P, optimize=True)
        z0, z1, z2 = coef[..., 0], coef[..., 1], coef[..., 2]
        u = yT - z0
        s11, s12, s22 = (z1 * z1).sum(1), (z1 * z2).sum(1), (z2 * z2).sum(1)
        r1, r2 = (u * z1).sum(1), (u * z2).sum(1)
        det = s11 * s22 - s12 ** 2
        a, b = (s22 * r1 - s12 * r2) / det, (s11 * r2 - s12 * r1) / det
        ph = np.arctan2(b, a)
        c = (r1 + 1j * r2) / yS.shape[1]
        e = np.exp(-1j * self.psi)
        return (self.w * np.exp(1j * ph) * e).sum(1).real, (self.w * (c * e).real).sum(1)

    def one(self, yA, yB):
        c1, t1 = self.direction(yA, yB)
        c2, t2 = self.direction(yB, yA)
        return (c1 + c2) / 2, (t1 + t2) / 2  # C_x, T


EST = Est()


def pooled(lA, lB, wts):
    """Patient-weighted C_x and T over cancers: lists of (B, n_c, 14) halves."""
    C = T = 0
    for a, b, w in zip(lA, lB, wts):
        c, t = EST.one(a, b)
        C, T = C + w * c, T + w * t
    return C / sum(wts), T / sum(wts)


# ---- design --------------------------------------------------------------------------------------------------------------

def basis(X, U, p=None):
    """Orthonormal basis of the strata-centred, standardised columns of X (patients x p); zero-padded to p columns."""
    Xc = U.centred(X)
    sd = Xc.std(0)
    Xc = Xc[:, sd > 1e-12] / sd[sd > 1e-12]
    u, s, _ = np.linalg.svd(Xc, full_matrices=False)
    Q = u[:, s > 1e-8 * s[0]]
    if p is not None and Q.shape[1] < p:
        Q = np.column_stack([Q, np.zeros((len(Q), p - Q.shape[1]))])
    return Q


class Design:
    def __init__(self, unit, n_rand, n_set):
        t0 = time.time()
        self.unit = unit
        U, B = BL.cached_blocks(unit)
        self.U, self.B = U, B
        N = U.n
        self.N = N
        self.slices, self.R, self.wts, self.hs = [], [], [], []
        i = 0
        for c, h in U.cancers.items():
            self.slices.append(slice(i, i + h.n))
            self.R.append(h.R)
            self.wts.append(float(h.n))
            self.hs.append(h)
            i += h.n
        D = pd.get_dummies(pd.Series(U.stratum), dtype=float).to_numpy()
        self.PD = np.eye(N) - D @ np.linalg.pinv(D)
        self.groups = [[np.flatnonzero(h.codes == k) for k in np.unique(h.codes)] for h in self.hs]
        real = {nm: (B[nm][0], B[nm][1]) for nm in ("B1", "B2", "B3", "B4", "Bstar")}
        real["comb"] = tuple(np.hstack([real[nm][k] for nm in ("B1", "B2", "B3", "B4")]) for k in (0, 1))
        self.real = {nm: (basis(a, U), basis(b, U)) for nm, (a, b) in real.items()}
        self.plant = {}
        for nm in ("B2", "B3"):
            X = U.centred((real[nm][0] + real[nm][1]) / 2)
            X = X / (X.std(0) + 1e-12)
            if X.shape[1] == 2:  # B3: whitened, so that the planted state is isotropic in the clock plane
                e, V = np.linalg.eigh(np.cov(X.T))
                X = X @ V @ np.diag(e ** -0.5) @ V.T
            self.plant[nm] = X
        rb = BL.random_blocks(U, B, n_rand)
        rb["comb"] = tuple(np.concatenate([rb[nm][k] for nm in ("B1", "B2", "B3", "B4")], axis=2) for k in (0, 1))
        self.rand = {}
        for nm in VARIANTS:
            p = rb[nm][0].shape[2]
            self.rand[nm] = tuple(np.stack([basis(rb[nm][k][j], U, p) for j in range(n_rand)]) for k in (0, 1))
        log(f"{unit}: design {N} patients, {len(self.slices)} cancers, real bases "
            f"{ {k: v[0].shape[1] for k, v in self.real.items()} }, random draws {n_rand} ({time.time() - t0:.0f}s)")
        self.companions(n_set)

    # -- residualisation and per-cancer views
    def resid(self, yA, yB, QA, QB):
        """Cross-fitted residuals of (B?, N, 14) halves: half A on half B's basis and vice versa. QA / QB: (N, p) or (B, N, p)."""
        def r(y, Q):
            if Q.ndim == 3 and y.shape[0] == 1:
                y = np.broadcast_to(y, (Q.shape[0],) + y.shape[1:])
            if Q.ndim == 2:
                return y - np.einsum("np,bpj->bnj", Q, np.einsum("np,bnj->bpj", Q, y))
            return y - np.einsum("bnp,bpj->bnj", Q, np.einsum("bnp,bnj->bpj", Q, y))
        return r(yA, QB), r(yB, QA)

    def views(self, y):
        """(B, N, 14) strata-centred global -> list of per-cancer (B, n_c, 14) re-centred on the cancer's own strata."""
        return [np.einsum("ij,bjk->bik", R, y[:, sl]) for sl, R in zip(self.slices, self.R)]

    def stats(self, yA, yB):
        return pooled(self.views(yA), self.views(yB), self.wts)

    # -- companions (real non-clock genes; replicate-independent)
    def companions(self, n_set):
        rng0 = np.random.default_rng([SEED, 1, VARIANTS.__len__()])
        keys = ["raw"] + VARIANTS
        res = {fam: {k: [] for k in keys} for fam in S.FAMILIES}
        U = self.U
        for f, fam in enumerate(S.FAMILIES):
            per = {k: [] for k in keys}
            for ci, (c, h) in enumerate(U.cancers.items()):
                lm = U.lm_full.reindex(list(U.genes) + list(BASE.genes)).dropna()
                ws = pseudo_waveforms(lm, n_set, np.random.default_rng([SEED, 2, f, ci]), BASE, fam)
                gi = np.array([[U.genes.index(g) for g in w.genes] for w in ws])
                yA = np.einsum("ij,bjk->bik", self.PD, U.L["A"][:, gi].transpose(1, 0, 2))
                yB = np.einsum("ij,bjk->bik", self.PD, U.L["B"][:, gi].transpose(1, 0, 2))
                sl, R = self.slices[ci], self.R[ci]
                for k in keys:
                    if k == "raw":
                        a, b = yA, yB
                    else:
                        a, b = self.resid(yA, yB, *self.real[k])
                    a, b = np.einsum("ij,bjk->bik", R, a[:, sl]), np.einsum("ij,bjk->bik", R, b[:, sl])
                    c_, t_ = EST.one(a, b)
                    per[k].append(c_)
            for k in keys:
                res[fam][k] = sum(w * v for w, v in zip(self.wts, per[k])) / sum(self.wts)
        self.comp = {k: dict(matched=res["matched"][k], responsive=res["responsive"][k]) for k in keys}
        self.q95 = {k: max(np.quantile(v["matched"], 0.95), np.quantile(v["responsive"], 0.95)) for k, v in self.comp.items()}
        log(f"{self.unit}: companions q95 (max of families) " + ", ".join(f"{k} {v:.3f}" for k, v in self.q95.items()))


# ---- simulation ----------------------------------------------------------------------------------------------------------

def simulate(D: Design, scen: str, r: float, rng) -> Sim:
    U = D.U
    cols = {}
    if scen == "b":
        th = rng.uniform(0, 2 * np.pi, D.N)
        s = r * np.column_stack([np.cos(th), np.sin(th)])
    else:
        X = D.plant[scen[2:]]
        M = rng.normal(size=(X.shape[1], 2))
        if X.shape[1] == 2:
            M = np.linalg.qr(M)[0]
        s = X @ M
        s *= r / np.sqrt(np.mean(np.sum(s ** 2, 1)))
    yA, yB = np.empty((D.N, G)), np.empty((D.N, G))
    for sl, h in zip(D.slices, D.hs):
        cA, cB = S.background(h, rng)
        st = s[sl]
        cA, cB = thin_clock(cA, BASE.X, st, rng), thin_clock(cB, BASE.X, st, rng)
        yA[sl] = np.log((cA + 0.5) / h.dA[:, None])
        yB[sl] = np.log((cB + 0.5) / h.dB[:, None])
    return Sim(D.PD @ yA, D.PD @ yB, _TOKEN)


def calibrate(D: Design, scen: str, reps: int, grid) -> tuple[float, pd.DataFrame]:
    rows = []
    for r in grid:
        v = []
        for rep in range(reps):
            sim = simulate(D, scen, r, np.random.default_rng([SEED, 3, SCEN.index(scen), rep, int(r * 1000)]))
            _need(sim)
            c, _ = D.stats(sim.yA[None], sim.yB[None])
            v.append(c[0])
        rows.append(dict(unit=D.unit, scenario=scen, r=r, C_x_median=float(np.median(v)), C_x_q10=float(np.quantile(v, .1)),
                         C_x_q90=float(np.quantile(v, .9))))
    t = pd.DataFrame(rows)
    r_star = float(np.interp(TARGET[D.unit], t.C_x_median.cummax().to_numpy(), t.r.to_numpy()))
    return r_star, t.assign(r_star=r_star)


def boot_idx(D: Design, nb, rng):
    out = []
    for gr, h in zip(D.groups, D.hs):
        idx = np.empty((nb, h.n), int)
        for g in gr:
            idx[:, g] = rng.choice(g, size=(nb, len(g)))
        out.append(idx)
    return out


def perm_null(D: Design, lA, lB, rng, n_perm):
    """Pooled null C_x and T: patients permuted within stratum, each gene independently, (A, B) pairs moved together."""
    C = T = 0
    cols = np.arange(G)
    for a, b, w, h in zip(lA, lB, D.wts, D.hs):
        idx = np.stack([h.perm_index(G, rng) for _ in range(n_perm)])
        c_, t_ = EST.one(a[0][idx, cols], b[0][idx, cols])
        C, T = C + w * c_, T + w * t_
    return C / sum(D.wts), T / sum(D.wts)


def analyse(sim: Sim, D: Design, scen: str, rng, n_perm, n_boot) -> dict:
    _need(sim)
    yA, yB = sim.yA[None], sim.yB[None]
    C_raw, T_raw = D.stats(yA, yB)
    row = dict(C_raw=float(C_raw[0]), T_raw=float(T_raw[0]))
    planted = None if scen == "b" else scen[2:]
    res = {v: D.resid(yA, yB, *D.real[v]) for v in VARIANTS}
    pv = {"comb", "Bstar"} | ({planted} if planted else {"B2", "B3"})
    boot_v = ["comb", "Bstar"] + ([planted] if planted else ["B2", "B3"])
    bidx = boot_idx(D, n_boot, rng) if n_boot else None
    vA, vB = D.views(yA), D.views(yB)
    if n_boot:
        bA = [a[0][i] for a, i in zip(vA, bidx)]
        bB = [b[0][i] for b, i in zip(vB, bidx)]
        _, Tb_raw = pooled(bA, bB, D.wts)
    _, null_t0 = perm_null(D, vA, vB, rng, n_perm)
    T0 = float(null_t0.mean())
    den = T_raw[0] - T0
    row["T0_raw_null"] = T0
    for v in VARIANTS:
        ra, rb = res[v]
        c, t = D.stats(ra, rb)
        share = 1 - (t[0] - T0) / den
        row[f"{v}_share_unc"] = float(1 - t[0] / T_raw[0])
        # generic absorption: random blocks of equal size, same cross-fit
        QA, QB = D.rand[v]
        qa, qb = D.resid(yA, yB, QA, QB)
        _, tr = D.stats(qa, qb)
        sh_r = 1 - (tr - T0) / den
        row.update({f"{v}_share": float(share), f"{v}_C_res": float(c[0]), f"{v}_rand_q95": float(np.quantile(sh_r, .95)),
                    f"{v}_rand_q50": float(np.median(sh_r)), f"{v}_beyond": bool(share > np.quantile(sh_r, .95))})
        if n_boot and v in boot_v:
            ra_, rb_ = D.views(ra), D.views(rb)
            _, tb = pooled([a[0][i] for a, i in zip(ra_, bidx)], [b[0][i] for b, i in zip(rb_, bidx)], D.wts)
            sb = 1 - (tb - T0) / (Tb_raw - T0)
            row.update({f"{v}_lo": float(np.quantile(sb, .025)), f"{v}_hi": float(np.quantile(sb, .975))})
        if v in pv:  # residual clock-shapedness: permutation p + companions
            null_c, null_t = perm_null(D, D.views(ra), D.views(rb), rng, n_perm)
            p = (1 + (null_c >= c[0]).sum()) / (1 + n_perm)
            row.update({f"{v}_p": float(p), f"{v}_pass": bool(p < 0.05 and c[0] > D.q95[v]), f"{v}_T0": float(null_t.mean())})
    # raw C_x pass for reference
    return row


_D: dict = {}


def task(t):
    unit, scen, rep, r, n_perm, n_boot = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    D = _D[unit]
    rng = np.random.default_rng([SEED, 4, ["cancer", "fibroblast"].index(unit), SCEN.index(scen), rep])
    sim = simulate(D, scen, r, rng)
    row = analyse(sim, D, scen, rng, n_perm, n_boot)
    return dict(unit=unit, scenario=scen, rep=rep, r=r, **row)


def summarise(R: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for (u, s), t in R.groupby(["unit", "scenario"]):
        for v in VARIANTS:
            d = dict(unit=u, scenario=s, block=v, reps=len(t), r=t.r.iloc[0], C_raw_median=t.C_raw.median(),
                     share_median=t[f"{v}_share"].median(), share_uncentred_median=t[f"{v}_share_unc"].median(), share_q10=t[f"{v}_share"].quantile(.1),
                     share_q90=t[f"{v}_share"].quantile(.9), rand_q95_median=t[f"{v}_rand_q95"].median(),
                     rand_q50_median=t[f"{v}_rand_q50"].median(), frac_beyond=t[f"{v}_beyond"].mean(),
                     frac_share_ge_0p7=(t[f"{v}_share"] >= 0.7).mean(),
                     frac_share_ge_0p7_and_beyond=((t[f"{v}_share"] >= 0.7) & t[f"{v}_beyond"]).mean(),
                     C_res_median=t[f"{v}_C_res"].median())
            if f"{v}_lo" in t:
                d.update(interval_width_median=(t[f"{v}_hi"] - t[f"{v}_lo"]).median(), lo_median=t[f"{v}_lo"].median(),
                         hi_median=t[f"{v}_hi"].median(), frac_interval_reaches_1=(t[f"{v}_hi"] >= 1).mean())
            if f"{v}_pass" in t:
                d.update(resid_pass_rate=t[f"{v}_pass"].mean(), resid_p_median=t[f"{v}_p"].median())
            rows.append(d)
    P = pd.DataFrame(rows)
    dec = []
    for u, t in P.groupby("unit"):
        t = t.set_index(["scenario", "block"])
        a = {b: t.loc[(f"a_{b}", b), "frac_share_ge_0p7_and_beyond"] for b in ("B2", "B3")}
        bp = t.loc[("b", "comb"), "resid_pass_rate"]
        dec.append(dict(unit=u, a_B2_joint=a["B2"], a_B3_joint=a["B3"], b_comb_resid_pass=bp,
                        a_B2_ok=a["B2"] >= .8, a_B3_ok=a["B3"] >= .8, b_ok=bp >= .8,
                        decidable=bool(a["B2"] >= .8 and a["B3"] >= .8 and bp >= .8),
                        b_Bstar_resid_pass=t.loc[("b", "Bstar"), "resid_pass_rate"]))
    return P, pd.DataFrame(dec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--units", default="cancer,fibroblast")
    ap.add_argument("--random", type=int, default=200)
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = OUT / ("check" if a.check else "")
    out.mkdir(parents=True, exist_ok=True)
    n_rand, n_set, n_perm, n_boot, reps, cal_reps = (a.random, N_SET, 500, 2000, a.reps, 20)
    if a.check:
        n_rand, n_set, n_perm, n_boot, reps, cal_reps = 12, 20, 40, 100, 2, 2
    grid = np.geomspace(0.5, 12, 16)
    t0 = time.time()
    units = a.units.split(",")
    for u in units:
        _D[u] = Design(u, n_rand, n_set)
    cal, rs = [], {}
    for u in units:
        for s in SCEN:
            r, t = calibrate(_D[u], s, cal_reps, grid)
            rs[(u, s)] = r
            cal.append(t)
            log(f"calibration {u} {s}: r = {r:.3f} (target C_x {TARGET[u]:.3f})")
    pd.concat(cal).to_csv(out / "calibration.csv", index=False)
    tasks = [(u, s, rep, rs[(u, s)], n_perm, n_boot) for u in units for s in SCEN for rep in range(reps)]
    log(f"{len(tasks)} replicates, {a.jobs} workers; setup {(time.time() - t0) / 60:.1f} min")
    rows = []
    with Pool(a.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(task, tasks, chunksize=1)):
            rows.append(r)
            if (i + 1) % max(1, len(tasks) // 40) == 0:
                log(f"{i + 1}/{len(tasks)} replicates, {(time.time() - t0) / 60:.1f} min")
    R = pd.DataFrame(rows).sort_values(["unit", "scenario", "rep"])
    R.to_csv(out / "replicates.csv", index=False)
    P, dec = summarise(R)
    P.to_csv(out / "power.csv", index=False)
    dec.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("power\n" + P.round(3).to_string(index=False))
    log("decision\n" + dec.to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
