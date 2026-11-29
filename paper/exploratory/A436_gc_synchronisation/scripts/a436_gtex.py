"""A436 Part B (registered in paper/docs/registered_experiments.md, "A436"): do GTEx tissues that hear the glucocorticoid signal
better than the same donor's other tissues keep more of the body's time?

Fast deaths (Hardy 1-2), tissues with >= 40 donors that pass the tissue-vs-other-tissues gate and keep >= 40 donors having
>= 3 analysed tissues; whole blood and testis are excluded (composition clock; weak-clock tissue) and reported apart.
y = donor's per-tissue contribution Re(m conj(b h)) / mean |m|^2 (m: tissue clock-plane state, h: the donor's host state
from the OTHER analysed tissues, b: complex regression of m on h within the tissue; local helper `contributions`, the
leave-tissue-out host is `Dataset.host(anchors=others)`).
x1 = relative GC score (within-tissue z of mean within-tissue z of log2 CPM of FKBP5 TSC22D3 ZBTB16 KLF9 DUSP1, minus the
donor's mean over its other analysed tissues); x2 = the same for NR3C1. Covariates: log depth, ischaemic time (of the sample),
age, sex. Pooled within-tissue slope of standardised residualised y on x, donor-count weights (A410 `units` / `pooled_slope`).

  power  counts per tissue, units, null SD of the pooled slope from 2,000 shuffles of x within tissue ([436, 8]), MDE = 2.49 SD,
         scored if MDE <= 0.20; companion pool sizes per decile. BLIND: no observed slope or correlation of any GC / NR3C1
         score with y or coupling is computed.   -> output/gtex_{power,counts,companion_pools,gate}.csv
  score  H436.3-4 (permutations [436, 7], donor-block bootstrap [436, 10], y companions on 200 matched pseudo-waveforms
         [436, 4], x companions 200 relative 5-gene scores [436, 5] / 200 single genes [436, 6], Holm), sensitivities, ventilated
         Hardy 0 side by side, Part C(i). NOT RUN before the power stage is read.
         -> output/gtex_{tests,companions,sensitivities,ventilated,across_tissues}.csv
Aggregates only: GTEx time of death, age and sex are controlled access; per-donor rows are never written.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A436_gc_synchronisation/scripts/a436_gtex.py --stage power --jobs 4
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "results" / "figure_2" / "scripts" / "organs"))
import clocksync as cs  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, IMMEDIATE_EARLY, RESPONSIVE_GENES  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.deviation import states as dev_states  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED = 436
WF = cs.gtex()  # the 14 clock genes
GC5 = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9", "DUSP1"]
SETS = {"gc": GC5, "gc_no_dusp1": [g for g in GC5 if g != "DUSP1"], "gc_a136": ["FKBP5", "TSC22D3", "ZBTB16", "KLF15", "DDIT4"]}
NR3C1 = "NR3C1"
EXTRA = sorted({g for v in SETS.values() for g in v} | {NR3C1})
EXCLUDED = ("Whole Blood", "Testis")
COVS = ["log_depth", "isch_h", "age", "male"]
MIN_DONORS, MIN_TISSUES = 40, 3
N_PERM, N_BOOT, N_SET, GATE_MDE = 10_000, 1000, 200, 0.20
N_BINS = 10


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---- data ------------------------------------------------------------------------------------------------------------

def load_cohort(hardy, genes):
    """(pseudobulk with one row per donor x tissue, donors) of a Hardy class; `genes`: list or "all"."""
    pb, donors = gtex.load(hardy=hardy, genes=genes, depth="sum")
    import _shared as S
    pb = pb.copy()
    pb["isch_h"] = S.sample_ischaemic_h(pb)
    return pb, donors


def candidates(pb):
    n = pb.groupby("compartment").donor.nunique()
    return sorted(t for t in n.index[n >= MIN_DONORS] if t not in EXCLUDED)


def gate_one(pb, tissue, others, n_perm):
    limit_threads(1)
    ds = cs.Dataset(pb[["donor", "compartment", "depth", *WF.genes]], anchors=others, waveform=WF)
    g = ds.gate(n_perm=n_perm, seed=0, targets=[tissue], hosts=others)
    return dict(tissue=tissue, gate_p_pairing=g.p_pairing, gate_p_acrophase=g.p_acrophase, gate_pass=bool(g.passes))


def select_tissues(pb, jobs, n_perm=1000):
    """Candidate tissues passing the gate vs the other candidates, then iterated >= 40 donors with >= 3 analysed tissues."""
    cand = candidates(pb)
    pbc = pb[pb.compartment.isin(cand)].reset_index(drop=True)
    G = pd.DataFrame(Parallel(n_jobs=jobs)(delayed(gate_one)(pbc, t, [o for o in cand if o != t], n_perm) for t in cand))
    keep = list(G.tissue[G.gate_pass])
    while True:
        sub = pbc[pbc.compartment.isin(keep)]
        k = sub.groupby("donor").compartment.transform("nunique")
        n3 = sub[k >= MIN_TISSUES].groupby("compartment").donor.nunique().reindex(keep).fillna(0)
        new = [t for t in keep if n3[t] >= MIN_DONORS]
        if len(new) == len(keep):
            break
        keep = new
    return cand, keep, G


# ---- scores ----------------------------------------------------------------------------------------------------------

def log2cpm(pb, genes):
    return np.log2(pb[list(genes)].to_numpy(float) / pb.depth.to_numpy(float)[:, None] * 1e6 + 1)


def zwithin(v, tissue):
    s = pd.Series(v)
    g = s.groupby(tissue.to_numpy())
    return ((s - g.transform("mean")) / g.transform(lambda x: x.std(ddof=0)).replace(0, np.nan)).to_numpy()


def relative_score(pb, genes):
    """Per row: within-tissue z of the mean within-tissue z of log2 CPM over `genes`, minus the donor's mean of that z over its
    other analysed rows (NaN with < 2 other tissues)."""
    L = log2cpm(pb, genes)
    zs = np.column_stack([zwithin(L[:, j], pb.compartment) for j in range(L.shape[1])]).mean(1)
    z = zwithin(zs, pb.compartment)
    s = pd.Series(z, index=pb.index)
    grp = pb.donor
    tot, n = s.groupby(grp).transform("sum"), s.groupby(grp).transform("count")
    rel = s - (tot - s) / (n - 1)
    rel[n < MIN_TISSUES] = np.nan
    return rel.to_numpy()


# ---- contributions (local helper: leave-tissue-out host) -----------------------------------------------------------

def contributions(pb, wf, tissues):
    """y per row of `pb` (NaN for donors lacking host or state): contribution of the row's tissue state m on the donor's host
    state h of the other `tissues`: Re(m conj(b h)) / mean |m|^2, b = sum m conj(h) / sum |h|^2 (m, h centred over the donors
    common to both). Local helper: clocksync has no public call returning per-donor contributions; the host is
    `Dataset.host(anchors=others)` and the states `clocksync.deviation.states`, as A410 `contrib`."""
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t = pb[["donor", "compartment", "depth", *wf.genes]].reset_index(drop=True)
    ds = cs.Dataset(t, anchors=list(tissues), waveform=wf)
    s = dev_states(t, wf)
    m_all = pd.Series(s.to_numpy(), index=pd.MultiIndex.from_arrays([t.donor.astype(str), t.compartment.astype(str)]))
    y = pd.Series(np.nan, index=m_all.index)
    for k in tissues:
        h = ds.host(anchors=[o for o in tissues if o != k])
        hz = pd.Series((h.x + 1j * h.y).to_numpy(), index=h.index.astype(str))
        m = m_all.xs(k, level=1)
        ids = m.index.intersection(hz.index)
        mk, hk = m[ids].to_numpy(), hz[ids].to_numpy()
        mk, hk = mk - mk.mean(), hk - hk.mean()
        b = (mk * np.conj(hk)).sum() / (np.abs(hk) ** 2).sum()
        y[[(i, k) for i in ids]] = np.real(mk * np.conj(b * hk)) / np.mean(np.abs(mk) ** 2)
    return y.reindex(pd.MultiIndex.from_arrays([t.donor.astype(str), t.compartment.astype(str)])).to_numpy()


# ---- units and slopes (A410) --------------------------------------------------------------------------------------

def resid(v, X):
    A = np.column_stack([np.ones(len(v)), X[:, X.std(0) > 0]]) if X.size else np.ones((len(v), 1))
    return v - A @ np.linalg.lstsq(A, v, rcond=None)[0]


def units(df, ycol, xcol, covs=COVS, extra=None):
    """Per tissue (>= 4 donors): covariate-residualised (plus `extra` columns, e.g. cos/sin time of death, for x only),
    standardised y and x, with donor ids."""
    out = []
    for k, g in df.dropna(subset=[ycol, xcol] + covs).groupby("compartment"):
        if len(g) < 4:
            continue
        X = g[covs].to_numpy(float)
        X = (X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1) if X.size else X
        y, x = g[ycol].to_numpy(float), g[xcol].to_numpy(float)
        if len(g) > X.shape[1] + 2:
            y, x = resid(y, X), resid(x, X)
        if extra is not None:
            x = resid(x, g[extra].to_numpy(float))
        if y.std() < 1e-12 or x.std() < 1e-12:
            continue
        out.append(dict(tissue=k, n=len(g), y=y / y.std(), x=x / x.std(), donor=g.donor.to_numpy()))
    return out


def pooled_slope(un):
    return float(sum(u["n"] * np.mean(u["y"] * u["x"]) for u in un) / sum(u["n"] for u in un))


def perm_null(un, n_perm, seed):
    rng = np.random.default_rng(seed)
    nul = np.zeros(n_perm)
    for u in un:
        P = np.argsort(rng.random((n_perm, u["n"])), axis=1)
        nul += u["n"] * (u["y"][None, :] * u["x"][P]).mean(1)
    return nul / sum(u["n"] for u in un)


def table(pb, y, xs, donors):
    d = pb[["donor", "compartment", "depth", "isch_h"]].copy()
    d["log_depth"] = np.log(d.pop("depth").astype(float))
    d["y"] = y
    for k, v in xs.items():
        d[k] = v
    dd = donors.reindex(d.donor)
    d["age"], d["male"], d["tod"] = dd.age.to_numpy(), dd.male.to_numpy(), dd.tod.to_numpy()
    d["cos_t"], d["sin_t"] = np.cos(2 * np.pi * d.tod / 24), np.sin(2 * np.pi * d.tod / 24)
    return d.drop(columns="tod").reset_index(drop=True)


# ---- companion pools -------------------------------------------------------------------------------------------------

def excluded_genes():
    return {canonical(g) for g in CLOCK_LIKE} | {canonical(g) for g in IMMEDIATE_EARLY} | {canonical(g) for g in A428_IEG} | {canonical(g) for g in RESPONSIVE_GENES} \
        | {canonical(g) for g in EXTRA} | {canonical(g) for g in WF.genes}


def gene_stats(pball):
    """Mean log2 CPM and mean count per gene over the analysed rows (genes with mean count >= 1)."""
    genes = [c for c in pball.columns if c not in ("donor", "compartment", "depth", "isch_h")]
    X = pball[genes].to_numpy(np.float32)
    cpm = np.log2(X / pball.depth.to_numpy(np.float32)[:, None] * 1e6 + 1).mean(0)
    keep = X.mean(0) >= 1
    return pd.Series(cpm, index=genes)[keep]


POOL_N = 1000
A428_IEG = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "ATF3", "NR4A1"]


def pools(lc):
    """For each GC gene / NR3C1 the POOL_N eligible genes nearest in mean log2 CPM (target excluded; eligible: expressed, not
    clock-like, immediate-early / glucocorticoid-responsive, nor a scoring gene). Fixed after the power note (deciles put every
    target in the top decile)."""
    ok = ~lc.index.map(canonical).isin(excluded_genes())
    elig = lc[ok]
    pool, rows = {}, []
    for g in EXTRA:
        if g not in lc.index:
            continue
        near = (elig - lc[g]).abs().sort_values(kind="stable").index[:POOL_N]
        pool[g] = near.to_numpy()
        rows.append(dict(gene=g, mean_log2cpm=float(lc[g]), pool_size=len(near), pool_min=float(lc[near].min()),
                         pool_max=float(lc[near].max()), eligible_genes=int(ok.sum())))
    return pool, pd.DataFrame(rows), lc.index.size


# ---- power -------------------------------------------------------------------------------------------------------------

def stage_power(args):
    OUT.mkdir(parents=True, exist_ok=True)
    pb, donors = load_cohort(gtex.FAST, "all")
    log(f"fast cohort {len(pb)} rows, {pb.donor.nunique()} donors, {pb.compartment.nunique()} tissues, {pb.shape[1]} columns")
    cand, keep, G = select_tissues(pb, args.jobs, n_perm=args.n_gate)
    log(f"gate: {len(keep)} of {len(cand)} candidate tissues kept")
    # counts
    allt = pb.groupby("compartment").donor.nunique()
    ana = pb[pb.compartment.isin(keep)].reset_index(drop=True)
    k = ana.groupby("donor").compartment.transform("nunique")
    ana3 = ana[k >= MIN_TISSUES].reset_index(drop=True)
    rows = []
    for t in sorted(allt.index):
        r = dict(tissue=t, donors_fast=int(allt[t]))
        if t in EXCLUDED:
            r.update(status="excluded", reason="whole blood (composition clock)" if t == "Whole Blood" else "testis (weak clock, reported apart)")
        elif t not in cand:
            r.update(status="excluded", reason=f"< {MIN_DONORS} donors")
        else:
            g = G[G.tissue == t].iloc[0]
            r.update(gate_p_pairing=g.gate_p_pairing, gate_p_acrophase=g.gate_p_acrophase, gate_pass=g.gate_pass)
            if t in keep:
                r.update(status="kept", reason="", donors_ge3=int(ana3[ana3.compartment == t].donor.nunique()))
            else:
                r.update(status="excluded", reason="gate failed" if not g.gate_pass else f"< {MIN_DONORS} donors with >= {MIN_TISSUES} tissues")
        rows.append(r)
    C = pd.DataFrame(rows)
    C.to_csv(OUT / "gtex_counts.csv", index=False)
    G.to_csv(OUT / "gtex_gate.csv", index=False)
    log("counts\n" + C.round(4).to_string(index=False))
    # companion pools (genes, deciles of mean log2 CPM on the analysed rows)
    lc = gene_stats(ana)
    pool, P, ng = pools(lc)
    P.insert(0, "expressed_genes", ng)
    P.to_csv(OUT / "gtex_companion_pools.csv", index=False)
    log("pools\n" + P.round(3).to_string(index=False))
    # y, x, units
    y = contributions(ana, WF, keep)
    xs = {"x1": relative_score(ana, GC5), "x2": relative_score(ana, [NR3C1])}
    df = table(ana, y, xs, donors)
    out = []
    for lab, xc in (("H436.3 relative GC score (x1)", "x1"), ("H436.4 relative NR3C1 (x2)", "x2")):
        un = units(df, "y", xc)
        nul = perm_null(un, 2000, [SEED, 8])
        sd = float(nul.std())
        out.append(dict(hypothesis=lab, tissues=len(un), donors=int(ana3.donor.nunique()), donor_tissue_units=int(sum(u["n"] for u in un)),
                        null_mean=float(nul.mean()), null_sd=sd, mde=2.49 * sd, gate=GATE_MDE, scored=bool(2.49 * sd <= GATE_MDE)))
    T = pd.DataFrame(out)
    T.to_csv(OUT / "gtex_power.csv", index=False)
    log("power\n" + T.round(4).to_string(index=False))


# ---- score (written, not run) ----------------------------------------------------------------------------------------

def slope_row(df, ycol, xcol, seed, extra=None):
    un = units(df, ycol, xcol, extra=extra)
    obs = pooled_slope(un)
    nul = perm_null(un, N_PERM, seed)
    return obs, float((np.sum(nul >= obs - 1e-12) + 1) / (N_PERM + 1)), float(nul.std()), int(sum(u["n"] for u in un)), len(un), un


def boot_ci(un, seed, n=N_BOOT):
    """Donor-block bootstrap (donors resampled jointly across tissues; y and x held at their residualised values)."""
    rng = np.random.default_rng(seed)
    ids = np.unique(np.concatenate([u["donor"] for u in un]))
    pos = [{d: np.flatnonzero(u["donor"] == d) for d in u["donor"]} for u in un]
    out = []
    for _ in range(n):
        draw = rng.choice(ids, len(ids))
        cnt = pd.Series(draw).value_counts()
        num = den = 0.0
        for u, p in zip(un, pos):
            w = np.zeros(u["n"])
            for d, c in cnt.items():
                if d in p:
                    w[p[d]] = c
            if w.sum() < 4:
                continue
            ym, xm = np.average(u["y"], weights=w), np.average(u["x"], weights=w)
            sy = np.sqrt(np.average((u["y"] - ym) ** 2, weights=w))
            sx = np.sqrt(np.average((u["x"] - xm) ** 2, weights=w))
            if sx < 1e-12 or sy < 1e-12:
                continue
            num += w.sum() * np.average((u["y"] - ym) * (u["x"] - xm), weights=w) / (sx * sy)
            den += w.sum()
        out.append(num / den if den else np.nan)
    return float(np.nanquantile(out, 0.025)), float(np.nanquantile(out, 0.975)), float(np.nanquantile(out, 0.05))


def pseudo_y(ana, keep, wf):
    return contributions(ana, wf, keep)


def stage_score(args):
    src = OUT.parent if OUT.name == "smoke" else OUT
    pw = pd.read_csv(src / "gtex_power.csv").set_index("hypothesis")
    scored = {"x1": bool(pw.scored.iloc[0]), "x2": bool(pw.scored.iloc[1])}
    cn = pd.read_csv(src / "gtex_counts.csv")  # tissue set and gates of the power stage (not recomputed)
    keep = list(cn.tissue[cn.status == "kept"])
    if OUT.name == "smoke":
        keep = keep[::6][:6]
    pb, donors = load_cohort(gtex.FAST, "all")
    ana = pb[pb.compartment.isin(keep)].reset_index(drop=True)
    lc = gene_stats(ana)
    pool, P, _ = pools(lc)
    P.to_csv(OUT / "gtex_companion_pools.csv", index=False)
    y = contributions(ana, WF, keep)
    xs = {"x1": relative_score(ana, GC5), "x2": relative_score(ana, [NR3C1]),
          "x1_no_dusp1": relative_score(ana, SETS["gc_no_dusp1"]), "x1_a136": relative_score(ana, SETS["gc_a136"])}
    df = table(ana, y, xs, donors)
    # y companions: 200 matched pseudo-waveforms
    frac = ana[lc.index.tolist()].div(ana.depth, axis=0)
    lm = np.log(frac.mean() + 1e-12)
    ws = pseudo_waveforms(lm, N_SET, np.random.default_rng([SEED, 4]), WF, "matched")
    ys = Parallel(n_jobs=args.jobs)(delayed(pseudo_y)(ana[["donor", "compartment", "depth", "isch_h", *w.genes]], keep, w) for w in ws)
    log("pseudo y done")
    rng5, rng6 = np.random.default_rng([SEED, 5]), np.random.default_rng([SEED, 6])
    sets5 = [[str(rng5.choice(pool[g])) for g in GC5] for _ in range(N_SET)]
    sets1 = [str(rng6.choice(pool[NR3C1])) for _ in range(N_SET)]
    rows, comp = [], []
    for lab, xc, sets in (("H436.3", "x1", sets5), ("H436.4", "x2", [[g] for g in sets1])):
        obs, p, sd, n, nt, un = slope_row(df, "y", xc, [SEED, 7])
        lo, hi, lo1 = boot_ci(un, [SEED, 10])
        ypw = np.array([pooled_slope(units(df.assign(yp=v), "yp", xc)) for v in ys])
        xcw = np.array([pooled_slope(units(df.assign(xc_=relative_score(ana, s)), "y", "xc_")) for s in sets])
        comp += [dict(hypothesis=lab, family="y pseudo-waveform", set=j, slope=v) for j, v in enumerate(ypw)]
        comp += [dict(hypothesis=lab, family="x random score" if xc == "x1" else "x random gene", set=j, slope=v) for j, v in enumerate(xcw)]
        rows.append(dict(hypothesis=lab, scored=scored[xc], tissues=nt, units=n, slope=obs, lo95=lo, hi95=hi, boot_lower_onesided95=lo1, null_sd=sd, p_one_sided=p,
                         y_q95=float(np.nanquantile(ypw, .95)), y_median=float(np.nanmedian(ypw)), x_q95=float(np.nanquantile(xcw, .95)),
                         x_median=float(np.nanmedian(xcw)), x_sd=float(np.nanstd(xcw))))
    T = pd.DataFrame(rows)
    order = np.argsort(T.p_one_sided.to_numpy())
    holm = np.empty(len(T), bool)
    ok = True
    for r, i in enumerate(order):
        ok = ok and T.p_one_sided.iloc[i] < 0.05 / (len(T) - r)
        holm[i] = ok
    T["holm_pass"] = holm
    T["pass"] = T.scored & T.holm_pass & (T.slope > T.y_q95) & (T.slope > T.x_q95) & (T.boot_lower_onesided95 > 0)
    T["small"] = T["pass"] & (T.slope < 0.05)
    T.to_csv(OUT / "gtex_tests.csv", index=False)
    pd.DataFrame(comp).to_csv(OUT / "gtex_companions.csv", index=False)
    log("tests\n" + T.round(4).to_string(index=False))
    # sensitivities (descriptive; pooled slopes only)
    S_ = []
    tz = ["cos_t", "sin_t"]
    for lab, xc in (("x1", "x1"), ("x2", "x2")):
        S_.append(dict(sensitivity="x residualised on cos/sin time of death", x=lab, **_s(df, "y", xc, extra=tz)))
    S_.append(dict(sensitivity="without DUSP1", x="x1", **_s(df, "y", "x1_no_dusp1")))
    S_.append(dict(sensitivity="A136 set (FKBP5 TSC22D3 ZBTB16 KLF15 DDIT4)", x="x1", **_s(df, "y", "x1_a136")))
    w13 = WF.drop(["PER1"])
    d13 = df.assign(y13=contributions(ana, w13, keep))
    for xc in ("x1", "x2"):
        S_.append(dict(sensitivity="y without PER1 (13 genes)", x=xc, **_s(d13, "y13", xc)))
    pd.DataFrame(S_).to_csv(OUT / "gtex_sensitivities.csv", index=False)
    # ventilated Hardy 0, same tissues
    pv, dv = load_cohort(gtex.VENTILATOR, "all")
    av = pv[pv.compartment.isin(keep)].reset_index(drop=True)
    tv = [t for t in keep if av[av.compartment == t].donor.nunique() >= 10]
    av = av[av.compartment.isin(tv)].reset_index(drop=True)
    dfv = table(av, contributions(av, WF, tv), {"x1": relative_score(av, GC5), "x2": relative_score(av, [NR3C1])}, dv)
    V = []
    for xc in ("x1", "x2"):
        V.append(dict(cohort="ventilated Hardy 0", x=xc, **_s(dfv, "y", xc)))
    pd.DataFrame(V).to_csv(OUT / "gtex_ventilated.csv", index=False)
    # Part C(i): across fast-cohort tissues, coupling vs tissue median NR3C1 / GC score (mean log2 CPM), with companions
    tc = pd.read_csv(ROOT / "results" / "figure_2" / "output" / "organs" / "tissues.csv")
    tc = tc[tc.cohort == "fast"].set_index("tissue").coupling
    pall = pb[pb.compartment.isin(set(tc.index))]

    def tmed(genes):
        return pd.Series(log2cpm(pall, genes).mean(1), index=pall.index).groupby(pall.compartment).median()

    def rho(m, tissues):
        return float(m.reindex(tissues).corr(tc.reindex(tissues), method="spearman"))

    brain = [t for t in tc.index if t.startswith("Brain")]
    rowsC = []
    for lab, genes, sets in (("GC score", GC5, sets5), ("NR3C1", [NR3C1], [[g] for g in sets1])):
        comp_all = [rho(tmed(s), [t for t in keep]) for s in sets]
        for scope, tl in (("analysed tissues", keep), ("analysed non-brain", [t for t in keep if t not in brain]),
                          ("blood + testis (apart)", [t for t in EXCLUDED if t in tc.index])):
            r = rho(tmed(genes), tl) if len(tl) > 2 else np.nan
            rowsC.append(dict(x=lab, scope=scope, tissues=len(tl), spearman=r,
                              comp_median=float(np.nanmedian(comp_all)) if scope == "analysed tissues" else np.nan,
                              comp_q05=float(np.nanquantile(comp_all, .05)) if scope == "analysed tissues" else np.nan,
                              comp_q95=float(np.nanquantile(comp_all, .95)) if scope == "analysed tissues" else np.nan))
    pd.DataFrame(rowsC).to_csv(OUT / "gtex_across_tissues.csv", index=False)
    log("done score")


def _s(df, y, x, extra=None):
    obs, p, sd, n, nt, _ = slope_row(df, y, x, [SEED, 7], extra=extra)
    return dict(slope=obs, null_sd=sd, p_one_sided=p, units=n, tissues=nt)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--n-gate", type=int, default=1000, help="permutations of each tissue gate (smoke tests: fewer)")
    ap.add_argument("--smoke", action="store_true", help="6 tissues, 4 companions, 100 permutations; output/smoke/")
    args = ap.parse_args()
    global OUT, N_PERM, N_BOOT, N_SET
    if args.smoke:
        OUT = OUT / "smoke"
        N_PERM, N_BOOT, N_SET = 100, 20, 4
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    (stage_power if args.stage == "power" else stage_score)(args)
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
