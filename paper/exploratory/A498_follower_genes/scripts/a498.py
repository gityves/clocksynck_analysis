"""A498 (registered in paper/docs/registered_experiments.md, "A498"): which genes follow the cancer cells' own clock, per cancer
and across cancers, and what do they have in common?  Gene-level version of A488 E1 on the A488 cancer-cell units (A486
half-split pseudobulks, A441 full host f, states residualised on the A486 strata).

Per cancer c and gene g (gene from one half, 14-gene clock state from the other, both directions averaged):
  r_own[c, g]  = complex correlation of the clock state residualised on f with the gene residualised on (Re f, Im f);
                 arg r_own = the gene's acrophase in the clock frame (GTEx frame of the 14-gene waveform).
  r_host[c, g] = complex correlation of f residualised on the clock state with the gene residualised on it.
  beta[c, g]   = 2 * complex regression slope of the gene on the residual clock state (relative amplitude).
Null: N_PERM permutations of patients within stratum (one permutation shared by all genes; half pairs moved
together); v[c, g] = mean |r_null|^2.  T_c = |r|^2 / v (~ Exp(1) under the null).
Pooled (genes present in >= MIN_CANCERS cancers):
  phase  R_g = sum_c n_c r_own[c, g] / sum n_c (common frame); null variance sum_c n_c^2 v[c, g] / (sum n_c)^2
         (cancers hold different patients: independent nulls); T_phase = |R|^2 / that, p = exp(-T_phase).
  any    T_any = sum_c T_c, p = Gamma(K, 1) tail.  Followers with cancer-specific phases.
  host   T_host = sum_c |r_host|^2 / v_host (Gamma tail): genes following the patient's time beyond the own clock.

  power   BLIND: real units with the clock genes replaced by a simulated clock (A486 background + thin_clock, r 1.0, a
          state independent of the host) and outputs injected into random genes (thin_clock with the gene's own
          waveform); every other gene is a null.                                                  -> output/power/
  score [--check]                                                                                  -> output/score/
  (characterisation: characterise.py)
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
sys.path.insert(0, str(PAPER / "exploratory/A488_cancer_outputs/scripts"))
sys.path.insert(0, str(PAPER / "exploratory/A496_output_classes/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats as sst  # noqa: E402

import a488 as R  # noqa: E402
import a496 as M  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
projector = R.projector
Waveform = R.Waveform

S, BASE = R.S, R.BASE
OUT = HERE.parents[1] / "output"
SEED = 498
N_PERM = 200
MIN_COUNT = 10.0  # mean summed (A + B) count per patient for a gene to enter a cancer
MIN_CANCERS = 5
R_CLOCK = 1.0
AMPS = (0.07, 0.134, 0.2)  # A488 programme amplitude: q10 ~0.07, median 0.134, q90 ~0.2
N_INJ = {0.07: 100, 0.134: 300, 0.2: 100}  # injected genes per amplitude per replicate
SETS = {"S50_100": (50, 0), "S100_50": (50, 50), "S200_25": (50, 150), "S500_20": (100, 400), "S500_10": (50, 450)}
log = R.log


# ---- per-cancer gene statistics ------------------------------------------------------------------------------------------

def zstate_counts(h, cA, cB, wf):
    L = projector(pd.DataFrame(cA + cB, columns=list(wf.genes)), wf, counts=True)
    out = []
    for c, d in ((cA, h.dA), (cB, h.dB)):
        b = (h.R @ np.log((c + 0.5) / d[:, None])) @ L.T
        out.append(b[:, 0] + 1j * b[:, 1])
    return out


def cres(z, x):
    z, x = z - z.mean(), x - x.mean()
    return z - (np.sum(z * np.conj(x)) / np.sum(abs(x) ** 2)) * x


def rres(Y, z):
    """Real columns of Y residualised on (Re z, Im z)."""
    X = np.column_stack([z.real, z.imag])
    X = X - X.mean(0)
    return Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]


def gstats(YA, YB, kA, kB, f):
    """Complex own|host, host|own correlations and relative amplitude for every column, both directions averaged."""
    own, host, beta = 0, 0, 0
    for Y, k in ((YB, kA), (YA, kB)):
        Y = Y - Y.mean(0)
        kt, yt = cres(k, f), rres(Y, f)
        ny = np.sqrt((yt ** 2).sum(0)) + 1e-12
        own = own + (kt @ yt) / (np.sqrt(np.sum(abs(kt) ** 2)) * ny) / 2
        beta = beta + (kt @ yt) / np.sum(abs(kt) ** 2)  # 2 * slope / 2 directions
        ft, yk = cres(f, k), rres(Y, k)
        host = host + (ft @ yk) / (np.sqrt(np.sum(abs(ft) ** 2)) * (np.sqrt((yk ** 2).sum(0)) + 1e-12)) / 2
    return own, host, beta


def cov2(z):
    """(3, G) null second moments E[x^2], E[y^2], E[xy] of complex permutation values z (P, G)."""
    return np.stack([np.mean(z.real ** 2, 0), np.mean(z.imag ** 2, 0), np.mean(z.real * z.imag, 0)])


def mahal(z, cv):
    """Half the squared Mahalanobis length of complex z under the 2 x 2 null covariance cv: Exp(1) for a Gaussian null."""
    a, b, c = cv
    det = np.maximum(a * b - c ** 2, 1e-300)
    return (b * z.real ** 2 - 2 * c * z.real * z.imag + a * z.imag ** 2) / det / 2


def unit_arrays(h, f, cA, cB, ck, n_perm, seed, wf=BASE, Z=None):
    """cA, cB: gene counts (n x G); ck: (cA, cB) of the clock genes of `wf`.  Observed values, null covariances, null draws.
    Z (post hoc E, n x K): patient scores removed from genes and clock states."""
    YA, YB = h.y(cA, cB)
    kA, kB = zstate_counts(h, *ck, wf)
    if Z is not None:
        Zc = Z - Z.mean(0)
        H = Zc @ np.linalg.pinv(Zc)
        YA, YB, kA, kB = YA - H @ YA, YB - H @ YB, kA - H @ kA, kB - H @ kB
    own, host, beta = gstats(YA, YB, kA, kB, f)
    rng = np.random.default_rng(seed)
    po, ph = np.empty((n_perm, YA.shape[1]), complex), np.empty((n_perm, YA.shape[1]), complex)
    for j in range(n_perm):
        idx = h.perm_index(1, rng)[:, 0]
        po[j], ph[j], _ = gstats(YA[idx], YB[idx], kA, kB, f)
    co, ch = cov2(po), cov2(ph)
    return dict(own=own, host=host, beta=beta, cov_own=co, cov_host=ch, null_own=po.astype(np.complex64),
                s_own=np.var(mahal(po, co), 0), s_host=np.var(mahal(ph, ch), 0))


def pooled(res: dict, w: dict, genes_all: list[str]):
    """Pooled per-gene table and pooled null T_phase draws (P, genes of the table) from per-cancer arrays."""
    cl = sorted(res)
    G = len(genes_all)
    gi = {g: i for i, g in enumerate(genes_all)}
    P = next(iter(res.values()))["null_own"].shape[0]
    K, wsum = np.zeros(G), np.zeros(G)
    num, bsum = np.zeros(G, complex), np.zeros(G, complex)
    cv, nnum = np.zeros((3, G)), np.zeros((P, G), np.complex64)
    Tany, Thost, Vany, Vhost = (np.zeros(G) for _ in range(4))
    for c in cl:
        d = res[c]
        ix = np.array([gi[g] for g in d["genes"]])
        K[ix] += 1
        wsum[ix] += w[c]
        num[ix] += w[c] * d["own"]
        bsum[ix] += w[c] * d["beta"]
        cv[:, ix] += w[c] ** 2 * d["cov_own"]  # cancers hold different patients: independent nulls
        nnum[:, ix] += w[c] * d["null_own"]
        Tany[ix] += mahal(d["own"], d["cov_own"])
        Thost[ix] += mahal(d["host"], d["cov_host"])
        Vany[ix] += d["s_own"]
        Vhost[ix] += d["s_host"]
    Rg = num / np.maximum(wsum, 1e-12)
    T = mahal(num, cv)
    t = pd.DataFrame(dict(gene=genes_all, cancers=K.astype(int), R_abs=abs(Rg), acro_h=(np.angle(Rg) * 12 / np.pi) % 24,
                          rel_amp=abs(bsum / np.maximum(wsum, 1e-12)), T_phase=T, p_phase=np.exp(-T),
                          T_any=Tany, p_any=gamma_mm(Tany, K, Vany), T_host=Thost, p_host=gamma_mm(Thost, K, Vhost)))
    keep = (t.cancers >= MIN_CANCERS).to_numpy()
    t = t[keep].reset_index(drop=True)
    for k in ("phase", "any", "host"):
        t[f"q_{k}"] = bh(t[f"p_{k}"].to_numpy())
    return t, mahal(nnum[:, keep].astype(complex), cv[:, keep]).astype(np.float32)


def gamma_mm(T, mean, var):
    """Upper tail of a Gamma with the given null mean and variance."""
    var = np.maximum(var, 1e-9)
    mean = np.maximum(mean, 1e-9)
    return sst.gamma.sf(T, mean ** 2 / var, scale=var / mean)


def set_test(t: pd.DataFrame, nullT: np.ndarray, members, bg_mask=None):
    """Competitive set test that keeps gene-gene correlation: observed mean T_phase of the set against the mean of
    expression-matched background genes, with the spread of the set mean under the patient permutations (Gamma)."""
    m = t.gene.isin(set(members)).to_numpy()
    if m.sum() < 10:
        return dict(size=int(m.sum()), score=np.nan, background=np.nan, ratio=np.nan, p=np.nan)
    bg_mask = np.ones(len(t), bool) if bg_mask is None else bg_mask
    b, v = t.ebin.to_numpy(), t.T_phase.to_numpy()
    bg = sum(n * v[bg_mask & ~m & (b == k)].mean() for k, n in pd.Series(b[m]).value_counts().items()) / m.sum()
    o = float(v[m].mean())
    var = float(np.var(nullT[:, m].mean(1)))
    return dict(size=int(m.sum()), score=o, background=float(bg), ratio=o / bg, p=float(gamma_mm(o, bg, var)))


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def universe(h):
    g = [x for x in h.genes if x not in set(BASE.genes)]
    m = (h.a[g].to_numpy(float) + h.b[g].to_numpy(float)).mean(0)
    return [x for x, v in zip(g, m) if v >= MIN_COUNT]


# ---- workers -------------------------------------------------------------------------------------------------------------

_W: dict = {}


def task_score(t):
    c, = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h, f = _W["halves"][c], _W["host"][c]
    genes = universe(h)
    cA, cB = h.counts(genes)
    Z = None
    if _W.get("pcs"):  # post hoc E: top principal components of non-clock expression (patient level, halves summed)
        yS = h.R @ np.log((cA + cB + 0.5) / (h.dA + h.dB)[:, None])
        yS = (yS - yS.mean(0)) / (yS.std(0) + 1e-9)
        Z = np.linalg.svd(yS, full_matrices=False)[0][:, :_W["pcs"]]
    d = unit_arrays(h, f, cA, cB, h.counts(BASE.genes), _W["n_perm"], [SEED, 1, _W["k"][c]], Z=Z)
    # clock genes (positive controls): leave-one-gene-out clock state, as A486 c_cross
    for i, g in enumerate(BASE.genes):
        keep = [j for j in range(len(BASE.genes)) if j != i]
        wf = Waveform(tuple(BASE.genes[j] for j in keep), np.asarray(BASE.amp)[keep], np.asarray(BASE.psi)[keep], name="loo")
        gA, gB = h.counts([g])
        e = unit_arrays(h, f, gA, gB, h.counts(wf.genes), _W["n_perm"], [SEED, 1, _W["k"][c]], wf, Z=Z)
        for k in ("own", "host", "beta", "s_own", "s_host"):
            d[k] = np.concatenate([d[k], e[k]])
        for k in ("cov_own", "cov_host"):
            d[k] = np.concatenate([d[k], e[k]], 1)
        d["null_own"] = np.concatenate([d["null_own"], e["null_own"]], 1)
        genes = genes + [g]
    d["genes"] = genes
    d["log_mean"] = h.log_mean.reindex(genes).to_numpy()
    return c, d


def task_power(t):
    rep, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h, f = _W["halves"][c], _W["host"][c]
    k = _W["k"][c]
    rng = np.random.default_rng([SEED, 3, rep, k])
    genes = universe(h)
    cA, cB = (x.copy() for x in h.counts(genes))
    theta = np.random.default_rng([SEED, 2, rep, k]).uniform(0, 2 * np.pi, h.n)
    st = np.column_stack([np.cos(theta), np.sin(theta)])
    bA, bB = S.background(h, rng)
    ck = (thin_clock(bA, BASE.X, R_CLOCK * st, rng), thin_clock(bB, BASE.X, R_CLOCK * st, rng))
    inj = _W["inj"][rep]
    gi = {g: i for i, g in enumerate(genes)}
    sel = inj[inj.gene.isin(gi)]
    if len(sel):
        ix = np.array([gi[g] for g in sel.gene])
        X = np.column_stack([sel.amp * np.cos(sel.psi), sel.amp * np.sin(sel.psi)])
        cA[:, ix] = thin_clock(cA[:, ix], X, R_CLOCK * st, rng)
        cB[:, ix] = thin_clock(cB[:, ix], X, R_CLOCK * st, rng)
    d = unit_arrays(h, f, cA, cB, ck, _W["n_perm"], [SEED, 4, rep, k])
    d["genes"] = genes
    return rep, c, d


def setup(args):
    halves, host = M.load_halves()
    cl = sorted(halves)
    _W.update(halves=halves, host=host, k={c: i for i, c in enumerate(cl)}, n_perm=args.perms, pcs=getattr(args, "pcs", 0))
    return halves, cl, {c: float(halves[c].n) for c in cl}


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    halves, cl, w = setup(args)
    cnt = {}
    for c in cl:
        for g in universe(halves[c]):
            cnt[g] = cnt.get(g, 0) + 1
    pool_genes = sorted(g for g, v in cnt.items() if v >= MIN_CANCERS)
    log(f"{len(cl)} cancers, {sum(w.values()):.0f} patients; {len(pool_genes)} genes in >= {MIN_CANCERS} cancers")
    inj = {}
    for rep in range(args.reps):
        rng = np.random.default_rng([SEED, 9, rep])
        g = rng.choice(pool_genes, sum(N_INJ.values()), replace=False)
        inj[rep] = pd.DataFrame(dict(gene=g, amp=np.repeat(AMPS, [N_INJ[a] for a in AMPS]), psi=rng.uniform(0, 2 * np.pi, len(g))))
    _W["inj"] = inj
    rows, cal, sets = [], [], []
    by = {}
    pool_ = Pool(args.jobs)
    for rep_, c_, d_ in pool_.imap(task_power, [(r, c) for r in range(args.reps) for c in cl], chunksize=1):
        by.setdefault(rep_, {})[c_] = d_
        if len(by[rep_]) < len(cl):
            continue
        rep, res_rep = rep_, by.pop(rep_)
        allg = sorted(set().union(*[set(d["genes"]) for d in res_rep.values()]))
        t, nullT = pooled(res_rep, w, allg)
        t = t.merge(inj[rep], on="gene", how="left")
        t["injected"] = t.amp.notna()
        lm = pd.concat([halves[c].log_mean for c in cl], axis=1).mean(1)
        t["expr_half"] = np.where(t.gene.map(lm) >= lm.reindex(t.gene).median(), "high", "low")
        nul = t[~t.injected]
        cal.append(dict(rep=rep, null_genes=len(nul), **{f"frac_p{k}<0.05": float((nul[f"p_{k}"] < .05).mean()) for k in ("phase", "any", "host")},
                        **{f"false_q{k}<0.1": int((nul[f"q_{k}"] < .1).sum()) for k in ("phase", "any", "host")}))
        for k in ("phase", "any"):
            disc = t[t[f"q_{k}"] < .1]
            for a in AMPS:
                for e in ("high", "low", "all"):
                    s = t[(t.amp == a) & ((t.expr_half == e) if e != "all" else True)]
                    rows.append(dict(rep=rep, stat=k, amp=a, expr=e, injected=len(s), recovered=float((s[f"q_{k}"] < .1).mean()),
                                     phase_err_h=float(np.median(abs(((s.acro_h - s.psi * 12 / np.pi) + 12) % 24 - 12))) if k == "phase" else np.nan,
                                     fdp=float((~disc.injected).mean()) if len(disc) else 0.0))
        t["ebin"] = pd.qcut(t.gene.map(lm), 10, labels=False)
        rs = np.random.default_rng([SEED, 11, rep])
        g134 = t[t.amp == 0.134].gene.to_numpy()
        nulls = t[~t.injected].gene.to_numpy()
        for name, (ni, nn) in SETS.items():
            mem = list(rs.choice(g134, ni, replace=False)) + list(rs.choice(nulls, nn, replace=False))
            r = set_test(t, nullT, mem, ~t.injected.to_numpy())
            sets.append(dict(rep=rep, set=name, kind="injected", **r))
            r0 = set_test(t, nullT, list(rs.choice(nulls, ni + nn, replace=False)), ~t.injected.to_numpy())
            sets.append(dict(rep=rep, set=name, kind="null", **r0))
        log(f"rep {rep} pooled ({(time.time() - t0) / 60:.1f} min)")
    pool_.close()
    T, C = pd.DataFrame(rows), pd.DataFrame(cal)
    T.to_csv(out / "replicates.csv", index=False)
    C.to_csv(out / "calibration.csv", index=False)
    summ = T.groupby(["stat", "amp", "expr"]).agg(power=("recovered", "mean"), fdp=("fdp", "mean"), phase_err_h=("phase_err_h", "median"),
                                                  injected=("injected", "mean")).reset_index()
    summ.to_csv(out / "power.csv", index=False)
    pd.set_option("display.width", 250)
    log("\n" + summ.round(3).to_string(index=False))
    log("\n" + C.mean().round(4).to_string())
    ST = pd.DataFrame(sets)
    ST.to_csv(out / "sets.csv", index=False)
    sp = ST.assign(pass_=ST.p < .05).groupby(["set", "kind"]).pass_.mean().unstack()
    sp.to_csv(out / "set_power.csv")
    log("\nset-level pass rate (p < 0.05)\n" + sp.round(3).to_string())
    pr = summ.set_index(["stat", "amp", "expr"]).power
    dec = dict(power_phase_median_high=float(pr.loc[("phase", 0.134, "high")]), power_phase_median_all=float(pr.loc[("phase", 0.134, "all")]),
               power_any_median_high=float(pr.loc[("any", 0.134, "high")]), fdp_phase=float(summ[summ.stat == "phase"].fdp.mean()),
               null_p05_phase=float(C["frac_pphase<0.05"].mean()))
    dec.update({f"set_power_{k}": float(sp.loc[k, "injected"]) for k in SETS})
    dec.update({f"set_type1_{k}": float(sp.loc[k, "null"]) for k in SETS})
    dec["gene_level_decidable"] = bool(dec["power_phase_median_high"] >= 0.7 and dec["fdp_phase"] <= 0.1)
    pd.DataFrame([dec]).to_csv(out / "decision.csv", index=False)
    log(f"decision {dec}; power done {(time.time() - t0) / 60:.1f} min")


def stage_score(args):
    out = OUT / (("check" if args.check else "score") + (f"_pc{args.pcs}" if args.pcs else ""))
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    halves, cl, w = setup(args)
    if args.check:
        for i, c in enumerate(cl):
            h = halves[c]
            R.scramble(h, [g for g in h.genes if g in h.a.columns], np.random.default_rng([SEED, 77, i]))
    with Pool(args.jobs) as pool_:
        res = dict(pool_.map(task_score, [(c,) for c in cl], chunksize=1))
    allg = sorted(set().union(*[set(d["genes"]) for d in res.values()]))
    t, nullT = pooled(res, w, allg)
    np.save(out / "null_T_phase.npy", nullT)  # rows: permutations; columns: genes of genes_pooled.csv.gz (unsorted order)
    lm = pd.concat([pd.Series(d["log_mean"], index=d["genes"]) for d in res.values()], axis=1).mean(1)
    t["log_mean"] = t.gene.map(lm)
    t["clock_gene"] = t.gene.isin(BASE.genes)
    t.to_csv(out / "genes_pooled.csv.gz", index=False)
    per = []
    for c in cl:
        d = res[c]
        T = mahal(d["own"], d["cov_own"])
        p = np.exp(-T)
        Th = mahal(d["host"], d["cov_host"])
        per.append(pd.DataFrame(dict(cancer=c, gene=d["genes"], r_abs=abs(d["own"]), acro_h=(np.angle(d["own"]) * 12 / np.pi) % 24,
                                     rel_amp=abs(d["beta"]), T_own=T, p_own=p, q_own=bh(p),
                                     T_host=Th, p_host=np.exp(-Th))))
    P = pd.concat(per, ignore_index=True)
    P.to_csv(out / "genes_per_cancer.csv.gz", index=False)
    s = dict(genes=len(t), **{f"q_{k}<0.1": int((t[f"q_{k}"] < .1).sum()) for k in ("phase", "any", "host")},
             **{f"q_{k}<0.25": int((t[f"q_{k}"] < .25).sum()) for k in ("phase", "any", "host")},
             null_p05_phase=float((t.p_phase < .05).mean()), per_cancer_q01=int((P.q_own < .1).sum()))
    pd.DataFrame([s]).to_csv(out / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    log(f"summary {s}")
    log("\nclock genes (positive controls)\n" + t[t.clock_gene].round(4).to_string(index=False))
    log("\ntop 40\n" + t[~t.clock_gene].sort_values("p_phase").head(40).round(4).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--perms", type=int, default=N_PERM)
    ap.add_argument("--pcs", type=int, default=0, help="post hoc E: remove this many expression PCs")
    args = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    stage_power(args) if args.stage == "power" else stage_score(args)


if __name__ == "__main__":
    main()
